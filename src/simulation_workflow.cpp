#include "simulation_workflow.h"
#include "gaussian_draws.h"
#include "breeding_rng.h"
#include "meiosis_core.h"
#include "packed_chromosome.h"
#include "bed_storage.h"
#include "metadata_storage.h"
#include <filesystem>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <locale>
#include <map>
#include <set>
#include <numeric>
#include <algorithm>
#include <limits>
#ifdef _WIN32
#include <chrono>
#include <thread>
#endif
namespace gsim::native {
namespace {
using U=std::uint64_t;using V=std::vector<double>;namespace fs=std::filesystem;
void need(bool x,const std::string& s){if(!x)throw std::runtime_error(s);}
std::string id(const std::string& s){need(!s.empty()&&s!="0"&&s.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_.-")==s.npos,"workflow identities must use nonempty ASCII letters/digits/_.- and cannot be 0");return s;}
std::vector<std::string> words(const std::string&s){std::istringstream in(s);in.imbue(std::locale::classic());std::vector<std::string> out;std::string x;while(in>>x)out.push_back(x);return out;}
U count(const std::string&s){need(!s.empty()&&s.find_first_not_of("0123456789")==s.npos,"integer setting must contain decimal digits");std::size_t at=0;auto n=std::stoull(s,&at);need(at==s.size(),"invalid integer");return n;}
double real(const std::string&s){std::istringstream in(s);in.imbue(std::locale::classic());double x;in>>x;need(bool(in)&&std::isfinite(x),"nonfinite/invalid numeric setting");in>>std::ws;need(in.eof(),"invalid numeric suffix");return x;}
V factor(const V&a,U q){return gaussian_lower(a,q);}

std::ofstream output(const fs::path&p){std::ofstream f(p,std::ios::binary);f.imbue(std::locale::classic());f<<std::setprecision(17);need(bool(f),"cannot open output: "+p.string());return f;}
U checksum(const fs::path&p){std::ifstream f(p,std::ios::binary);need(bool(f),"cannot checksum input");U h=14695981039346656037ULL;char buf[65536];while(f){f.read(buf,sizeof buf);for(std::streamsize i=0;i<f.gcount();++i){h^=static_cast<unsigned char>(buf[i]);h*=1099511628211ULL;}}need(f.eof(),"checksum read error");return h;}
std::vector<U> sample(const std::vector<metadata::SimulationSampleMetadata>&p,U k,U seed){std::vector<U> ix(p.size()),keys(p.size());std::iota(ix.begin(),ix.end(),0);for(U i=0;i<p.size();++i)keys[i]=breeding::stream(seed,p[i].individual_id,"rank","sampling")();std::partial_sort(ix.begin(),ix.begin()+k,ix.end(),[&](U a,U b){return keys[a]==keys[b]?p[a].individual_id<p[b].individual_id:keys[a]<keys[b];});ix.resize(k);return ix;}


void publish_simulation(const fs::path& stage, const fs::path& out) {
    for (unsigned attempt = 0;; ++attempt) {
        need(!fs::exists(out), "preserve existing simulation output");
        std::error_code error;
        fs::rename(stage, out, error);
        if (!error) break;
#ifdef _WIN32
        if (attempt < 19 && (error == std::errc::permission_denied || error == std::errc::device_or_resource_busy)) {
            std::this_thread::sleep_for(std::chrono::milliseconds(25));
            continue;
        }
#endif
        throw fs::filesystem_error("cannot publish marker-free simulation", stage, out, error);
    }
}

void simulate_crosses(const std::map<std::string,std::string>& settings,
                      const std::string& destination) {
    need(settings.size() == 11, "invalid cross simulation settings");
    const auto trait = id(settings.at("trait"));
    const U seed = count(settings.at("seed")), visits = count(settings.at("records_per_cross"));
    const U rows = count(settings.at("pool1_parents")), columns = count(settings.at("pool2_parents"));
    const double r = real(settings.at("pool1_correlation")), c = real(settings.at("pool2_correlation"));
    const double v1 = real(settings.at("pool1_variance")), v2 = real(settings.at("pool2_variance"));
    const double vs = real(settings.at("specific_variance")), vr = real(settings.at("residual_variance"));
    need(rows >= 2 && rows <= 64 && columns >= 2 && columns <= 64 && visits >= 2 && visits <= 64 &&
         seed <= 9007199254740989ULL, "invalid cross dimensions, replicates or seed");
    need(std::abs(r) < 1. && std::abs(c) < 1. && v1 > 0. && v2 > 0. && vs > 0. && vr > 0.,
         "invalid cross correlation or variance");
    const fs::path out = fs::absolute(destination).lexically_normal();
    const fs::path stage = out.string()+".staging";
    need(!fs::exists(out) && !fs::exists(stage), "preserve existing simulation output/staging directory");
    need(fs::is_directory(out.parent_path()), "simulation output parent must exist");
    need(fs::create_directory(stage), "cannot reserve the simulation staging directory");
    const auto parent = [](char pool, U index) { return pool+std::to_string(index+1); };
    const auto correlated = [](V& values, U size, U stride, double rho) {
        const double scale = std::sqrt((1.-rho)*(1.+rho));
        for (U i = 1; i < size; ++i)
            values[i*stride] = rho*values[(i-1)*stride]+scale*values[i*stride];
    };
    auto write_pool = [&](const char* filename, char prefix, U size, double rho) {
        auto stream = output(stage/filename);
        stream << "coordinate";
        for (U j = 0; j < size; ++j) stream << ',' << parent(prefix,j);
        stream << '\n';
        for (U i = 0; i < size; ++i) {
            stream << parent(prefix,i);
            for (U j = 0; j < size; ++j)
                stream << ',' << std::pow(rho, static_cast<int>(i>j ? i-j : j-i));
            stream << '\n';
        }
        stream.close();
        need(bool(stream), "parent covariance write failed");
    };
    write_pool("pool1.csv",'P',rows,r);
    write_pool("pool2.csv",'Q',columns,c);
    V first(rows), second(columns);
    for (U i = 0; i < rows; ++i)
        first[i] = breeding::stream(seed,parent('P',i),trait,"cross_gca1").normal();
    for (U j = 0; j < columns; ++j)
        second[j] = breeding::stream(seed,parent('Q',j),trait,"cross_gca2").normal();
    correlated(first,rows,1,r);
    correlated(second,columns,1,c);
    V specific(rows*columns);
    for (U j = 0; j < columns; ++j)
        for (U i = 0; i < rows; ++i)
            specific[i+j*rows] = breeding::stream(seed,parent('P',i),parent('Q',j),"cross_sca").normal();
    const double row_scale = std::sqrt((1.-r)*(1.+r)), column_scale = std::sqrt((1.-c)*(1.+c));
    for (U j = 0; j < columns; ++j)
        for (U i = 1; i < rows; ++i)
            specific[i+j*rows] = r*specific[i-1+j*rows]+row_scale*specific[i+j*rows];
    for (U j = 1; j < columns; ++j)
        for (U i = 0; i < rows; ++i)
            specific[i+j*rows] = c*specific[i+(j-1)*rows]+column_scale*specific[i+j*rows];
    auto crosses = output(stage/"crosses.csv");
    auto observed = output(stage/"phenotypes.csv");
    auto truth = output(stage/"true_cross_values.csv");
    crosses << "cross,parent1,parent2\n";
    observed << "record_id,cross,parent1,parent2,phenotype\n";
    truth << "cross,trait,gca1,gca2,sca,true_breeding_value\n";
    for (U i = 0; i < rows; ++i)
        for (U j = 0; j < columns; ++j) {
            const auto one = parent('P',i), two = parent('Q',j), cross = one+"_"+two;
            const double a = std::sqrt(v1)*first[i], b = std::sqrt(v2)*second[j];
            const double s = std::sqrt(vs)*specific[i+j*rows];
            crosses << cross << ',' << one << ',' << two << '\n';
            truth << cross << ',' << trait << ',' << a << ',' << b << ',' << s << ',' << a+b+s << '\n';
            for (U visit = 0; visit < visits; ++visit) {
                const auto record = cross+":"+std::to_string(visit+1);
                const double residual = std::sqrt(vr)*breeding::stream(seed,record,trait,"cross_residual").normal();
                observed << record << ',' << cross << ',' << one << ',' << two << ',' << a+b+s+residual << '\n';
            }
        }
    crosses.close(); observed.close(); truth.close();
    need(bool(crosses) && bool(observed) && bool(truth), "cross data write failed");
    auto manifest = output(stage/"simulation.json");
    manifest << "{\n  \"format\": \"gsim.crosses/v1\",\n  \"seed\": " << seed
             << ",\n  \"crosses\": " << rows*columns << ",\n  \"observation_units\": " << rows*columns*visits
             << ",\n  \"genotyped\": 0,\n  \"markers\": 0,\n  \"files_fnv1a64\": {";
    const std::vector<std::string> files{"pool1.csv","pool2.csv","crosses.csv","phenotypes.csv","true_cross_values.csv"};
    for (std::size_t i = 0; i < files.size(); ++i)
        manifest << (i ? ",\n" : "\n") << "    " << std::quoted(files[i]) << ": "
                 << std::quoted(std::to_string(checksum(stage/files[i])));
    manifest << "\n  }\n}\n";
    manifest.close();
    need(bool(manifest), "cross simulation manifest write failed");
    publish_simulation(stage, out);
}

// Draw a Gaussian additive effect without marker inputs. Each herd is an
// independent, parent-first pedigree, so only one relationship matrix is live.
void simulate_marker_free(const std::map<std::string,std::string>& settings,
                          const std::string& destination) {
    const std::set<std::string> allowed{
        "relationship", "animals", "herd_size", "generations", "traits", "seed",
        "phenotyped", "records_per_individual", "missing_rate", "maximum_memory_bytes",
        "genetic_covariance", "residual_covariance", "individual_environment_covariance",
        "serial_residual_type", "serial_residual_parameter", "residual_structure", "incidence_weights", "environment_pair_correlation",
        "weight_range", "measurement_scale_range", "measurement_loadings",
        "regression_family", "regression_degree", "regression_center", "regression_scale",
        "regression_periods", "regression_environment_scope", "site_visit_covariance",
        "base_group_mode", "base_gamma", "base_group_covariance", "base_group_contrast",
        "spatial_rows", "spatial_columns", "spatial_trials",
        "external_relationship", "residual_S1_covariance", "residual_S2_covariance"
    };
    for (const auto& item : settings)
        need(allowed.count(item.first), "unknown marker-free setting: " + item.first);
    auto get = [&](const char* key, const char* fallback) {
        const auto found = settings.find(key);
        return found == settings.end() ? std::string(fallback) : found->second;
    };
    const bool spatial = settings.count("spatial_rows") != 0;
    const bool grouped = settings.count("residual_S1_covariance") != 0;
    need(grouped == (settings.count("residual_S2_covariance") != 0) &&
         static_cast<int>(spatial)+static_cast<int>(grouped)+
             static_cast<int>(settings.count("residual_covariance")) == 1,
         "specify a residual covariance, grouped residual covariances or spatial trials");
    for (const auto key : {"relationship", "animals", "traits", "genetic_covariance"})
        need(settings.count(key), std::string("missing marker-free setting: ") + key);
    const auto relationship = settings.at("relationship");
    const bool pedigree = relationship == "pedigree";
    need(pedigree || relationship == "identity", "relationship must be pedigree or identity");
    const auto traits = words(settings.at("traits"));
    const U q = traits.size();
    need(q > 0 && q <= 64, "marker-free simulation supports 1..64 traits");
    std::set<std::string> distinct;
    for (const auto& trait : traits)
        need(distinct.insert(id(trait)).second && trait != "animal" && trait != "record_id"
             && trait != "cohort" && trait != "visit", "duplicate or reserved marker-free trait name");
    const U n = count(settings.at("animals"));
    const U seed = count(get("seed", "1"));
    const U observed = count(get("phenotyped", settings.at("animals").c_str()));
    const U visits = count(get("records_per_individual", "2"));
    const U budget = count(get("maximum_memory_bytes", "4294967296"));
    const double missing = real(get("missing_rate", "0"));
    need(n > 0 && n < std::numeric_limits<U>::max() && observed > 0 && observed <= n,
         "invalid marker-free animal or phenotype count");
    need(seed <= 9007199254740989ULL && visits > 0 && visits <= std::numeric_limits<U>::max()/observed/q,
         "invalid marker-free seed or record count");
    need(missing >= 0. && missing < 1., "missing_rate must be in [0,1)");
    const bool serial = settings.count("serial_residual_type") != 0;
    need(serial == (settings.count("serial_residual_parameter") != 0),
         "serial residual requires its type and parameter");
    double lag_one = 0.;
    std::string serial_type;
    double serial_parameter = 0.;
    if (serial) {
        serial_type = settings.at("serial_residual_type");
        serial_parameter = real(settings.at("serial_residual_parameter"));
        if (serial_type == "ar1") {
            need(std::abs(serial_parameter) < 1., "AR(1) correlation must be inside (-1,1)");
            lag_one = serial_parameter;
        } else {
            need(serial_type == "exponential" && serial_parameter > 0.,
                 "serial residual requires ar1 correlation or positive exponential rate");
            lag_one = std::exp(-serial_parameter);
        }
        need(visits >= 2 && std::abs(lag_one) < 1.,
             "serial residual requires repeated visits and nonsingular innovations");
    }
    const double innovation_scale = std::sqrt((1. - lag_one)*(1. + lag_one));
    const bool block = settings.count("residual_structure") != 0;
    need(!block || (!serial && settings.at("residual_structure") == "supplied_blocks" && visits <= 256/q),
         "supplied residual blocks require at most 256 visit-by-trait coordinates and no serial residual");
    const U residual_dimension = block ? visits*q : q;
    const bool precision = settings.count("weight_range") != 0;
    need(precision == (settings.count("measurement_scale_range") != 0) &&
         precision == (settings.count("measurement_loadings") != 0),
         "observation precision requires weight_range, measurement_scale_range and measurement_loadings");
    V weight_range, measurement_range, measurement_loadings;
    if (precision) {
        need(!block && !serial, "observation precision requires independent visits");
        for (const auto& value : words(settings.at("weight_range"))) weight_range.push_back(real(value));
        for (const auto& value : words(settings.at("measurement_scale_range"))) measurement_range.push_back(real(value));
        for (const auto& value : words(settings.at("measurement_loadings"))) measurement_loadings.push_back(real(value));
        need(weight_range.size() == 2 && weight_range[0] > 0. && weight_range[0] <= weight_range[1] &&
             measurement_range.size() == 2 && measurement_range[0] >= 0. && measurement_range[0] <= measurement_range[1] &&
             measurement_loadings.size() == q, "invalid observation precision ranges or trait loadings");
        need(!distinct.count("measurement_scale"), "observation precision reserves measurement_scale");
        for (const auto& trait : traits)
            need(!distinct.count("precision_"+trait), "observation precision reserves precision columns");
    }
    need(pedigree || (!settings.count("herd_size") && !settings.count("generations")),
         "herd_size and generations require a pedigree");
    const U herd = pedigree ? count(get("herd_size", "0")) : 1;
    const U generations = pedigree ? count(get("generations", "0")) : 1;
    need(herd > 0 && n % herd == 0 && generations > 0 && herd % generations == 0,
         "pedigree requires complete herds with equally sized generations");
    const U width = herd / generations;
    need(!pedigree || (width >= 2 && width % 2 == 0), "each pedigree generation needs two equal parent pools");
    const bool paired_environment = settings.count("environment_pair_correlation") != 0;
    const double pair_correlation = paired_environment ? real(settings.at("environment_pair_correlation")) : 0.;
    const double pair_innovation = std::sqrt((1. - pair_correlation)*(1. + pair_correlation));
    need(!paired_environment || (pedigree && std::abs(pair_correlation) < 1.
                                && settings.count("individual_environment_covariance")),
         "paired environment requires pedigree, individual_environment and correlation inside (-1,1)");
    const bool weighted = settings.count("incidence_weights") != 0;
    V weights;
    if (weighted) {
        need(pedigree && herd > 1, "weighted incidence requires a multi-animal pedigree herd");
        const auto entries = words(settings.at("incidence_weights"));
        need(entries.size() > 1 && entries.size()-1 == visits,
             "weighted incidence requires one contributor weight per visit");
        for (const auto& entry : entries) weights.push_back(real(entry));
        need(!distinct.count("contributor") && !distinct.count("contribution"),
             "weighted incidence reserves contributor and contribution column names");
    }
    const bool regression = settings.count("regression_family") != 0;
    for (const auto key : {"regression_degree", "regression_center", "regression_scale",
                           "regression_periods", "regression_environment_scope"})
        need(regression == (settings.count(key) != 0), "incomplete regression settings");
    const auto family = get("regression_family", "power");
    const U degree = count(get("regression_degree", "0"));
    const U periods = count(get("regression_periods", "1"));
    const double center = real(get("regression_center", "0"));
    const double scale = real(get("regression_scale", "1"));
    const auto scope = get("regression_environment_scope", "animal");
    need((family == "power" || family == "legendre") && degree <= 4 && (!regression || degree > 0) &&
         periods > 0 && periods <= visits && scale > 0. && (scope == "animal" || scope == "animal_period"),
         "invalid regression settings");
    const bool site_visit = settings.count("site_visit_covariance") != 0;
    need((!site_visit || regression) && !(regression && paired_environment),
         "site_visit requires regression, which does not combine with paired environment");
    need(!regression || (!distinct.count("period") && !distinct.count("site_visit")),
         "regression reserves period and site_visit column names");
    const auto group_mode = get("base_group_mode", "none");
    const bool groups = group_mode != "none", random_groups = group_mode == "random";
    const bool phantom = group_mode == "phantom", meta = settings.count("base_gamma") != 0;
    need(!groups || random_groups || phantom || group_mode == "fixed", "invalid group mode");
    need((!groups && !meta) || (pedigree && !regression && !weighted && !paired_environment),
         "base groups require pedigree with constant individual effects");
    need(random_groups == (settings.count("base_group_covariance") != 0) &&
         (groups && !random_groups) == (settings.count("base_group_contrast") != 0),
         "base groups require matching covariance or fixed contrast");
    need(!phantom || !meta, "phantom groups and metafounders need separate parent assignments");
    const U basis_count = degree+1, genetic_dimension = q*basis_count;
    need(spatial == (settings.count("spatial_columns") != 0) &&
         spatial == (settings.count("spatial_trials") != 0), "incomplete spatial trial settings");
    const U field_rows = count(get("spatial_rows", "1")), field_columns = count(get("spatial_columns", "1"));
    V spatial_trials;
    if (spatial) {
        need(pedigree && q == 1 && field_rows >= 2 && field_columns >= 2 &&
             herd%field_rows == 0 && herd/field_rows == field_columns && !precision && !serial &&
             !block && !regression && !weighted && !meta && !groups && observed == n && missing == 0.,
             "spatial trials require one complete one-trait pedigree herd per grid");
        need(!distinct.count("trial") && !distinct.count("field") && !distinct.count("row") && !distinct.count("column"),
             "spatial trials reserve trial, field, row and column");
        const auto parameters = words(settings.at("spatial_trials"));
        need(parameters.size()%4 == 0 && parameters.size()/4 == visits, "spatial trial count differs from visits");
        for (const auto& value : parameters) spatial_trials.push_back(real(value));
        for (U v = 0; v < visits; ++v) {
            const auto* trial = spatial_trials.data()+4*v;
            need(trial[0] > 0. && trial[1] > 0. && std::abs(trial[2]) < 1. && std::abs(trial[3]) < 1.,
                 "invalid spatial variance, nugget or correlation");
        }
    }
    const bool export_relationship = settings.count("external_relationship") != 0;
    need(!export_relationship || (settings.at("external_relationship") == "1" && pedigree && !meta && n <= 4096),
         "external relationship export requires an ordinary pedigree of up to 4096 animals");
    need(!grouped || (!block && !serial && !precision && visits >= 2 && !distinct.count("site")),
         "grouped residuals require independent repeated visits and reserve site");
    const auto max_size = std::numeric_limits<std::size_t>::max();
    need(herd <= max_size/herd && herd <= max_size/genetic_dimension && visits <= max_size/q && n <= max_size &&
         (!spatial || visits <= max_size/herd),
         "marker-free simulation extent overflow");
    // Include selection rankings only if a subset is requested.
    const long double bytes = 8.L*herd*herd + (8.L*genetic_dimension + 16.L)*herd
        + (observed < n ? 17.L*n : 0.L) + 32.L*q*q + 64.L*q
        + (settings.count("individual_environment_covariance") ? 16.L*q*q : 0.L)
        + (block ? 24.L*residual_dimension*residual_dimension + 16.L*residual_dimension : 0.L)
        + (paired_environment ? 8.L*herd*q : 0.L) + (weighted ? 48.L*visits : 0.L)
        + (regression ? 40.L*genetic_dimension*genetic_dimension + 8.L*genetic_dimension*periods : 0.L)
        + (site_visit ? 8.L*visits*q : 0.L) + ((meta || groups) ? 16.L*herd + 16.L*q*q : 0.L)
        + (spatial ? 16.L*visits*herd + 16.L*herd : 0.L) + (grouped ? 16.L*q*q : 0.L);
    need(bytes <= budget, "marker-free working-memory admission exceeds maximum_memory_bytes");

    auto covariance = [&](const char* key, U dimension) {
        auto entries = words(settings.at(key));
        need(entries.size() == dimension*dimension, std::string(key) + " covariance extent mismatch");
        V values;
        values.reserve(entries.size());
        for (const auto& value : entries) values.push_back(real(value));
        try {
            return factor(values, dimension);
        } catch (const std::runtime_error&) {
            throw std::runtime_error(std::string(key) + " must be symmetric positive definite");
        }
    };
    const V genetic_factor = covariance("genetic_covariance", genetic_dimension);
    const V residual_factor = spatial || grouped ? V{} : covariance("residual_covariance", residual_dimension);
    const V residual_s1 = grouped ? covariance("residual_S1_covariance", q) : V{};
    const V residual_s2 = grouped ? covariance("residual_S2_covariance", q) : V{};
    const V environment_factor = settings.count("individual_environment_covariance")
        ? covariance("individual_environment_covariance", genetic_dimension) : V{};
    const V site_factor = site_visit ? covariance("site_visit_covariance", q) : V{};
    const V base_factor = meta ? covariance("base_gamma", 2) : V{};
    const V group_factor = random_groups ? covariance("base_group_covariance", q) : V{};
    V gamma, group_effects(2*q), base_effects(2*q);
    if (meta) {
        for (const auto& value : words(settings.at("base_gamma"))) gamma.push_back(real(value));
        need(gamma[0] < 2. && gamma[3] < 2., "metafounder diagonal must be below two");
    }
    if (groups && !random_groups) {
        const auto contrast = words(settings.at("base_group_contrast"));
        need(contrast.size() == q, "fixed group contrast must match traits");
        for (U t = 0; t < q; ++t) group_effects[q+t] = real(contrast[t]);
    }
    std::vector<std::string> coefficient_labels;
    for (const auto& trait : traits)
        for (U component = 0; component < basis_count; ++component)
            coefficient_labels.push_back(regression ? trait + ":" + std::to_string(component) : trait);
    const auto label = [](U animal) { return "A" + std::to_string(animal + 1); };
    std::vector<unsigned char> selected;
    if (observed < n) {
        std::vector<std::pair<U,U>> ranking;
        ranking.reserve(n);
        for (U i = 0; i < n; ++i)
            ranking.emplace_back(breeding::stream(seed, label(i), "rank", "marker_free_sampling")(), i);
        std::partial_sort(ranking.begin(), ranking.begin() + observed, ranking.end());
        selected.resize(n);
        for (U i = 0; i < observed; ++i) selected[ranking[i].second] = 1;
    }

    const fs::path out = fs::absolute(destination).lexically_normal();
    const fs::path stage = out.string() + ".staging";
    need(!fs::exists(out) && !fs::exists(stage), "preserve existing simulation output/staging directory");
    need(fs::is_directory(out.parent_path()), "simulation output parent must exist");
    need(fs::create_directory(stage), "cannot reserve the simulation staging directory");
    auto ped = output(stage/"pedigree.csv");
    auto truth = output(stage/"true_breeding_values.csv");
    auto phenotypes = output(stage/"phenotypes.csv");
    std::ofstream environment_levels, environment_relationship, prediction_grid, curve_truth;
    std::ofstream group_assignments, base_assignments, external_relationship;
    if (export_relationship) {
        external_relationship = output(stage/"external_relationship.csv");
        external_relationship << "coordinate";
        for (U i = 0; i < n; ++i) external_relationship << ',' << label(i);
        external_relationship << '\n';
    }
    if (groups && !phantom) {
        group_assignments = output(stage/"group_assignments.csv");
        group_assignments << "animal,parent1_group,parent2_group\n";
    }
    if (meta) {
        base_assignments = output(stage/"base_assignments.csv");
        base_assignments << "animal,parent1_group,parent2_group\n";
        auto base_file = output(stage/"base_covariance.csv");
        base_file << "coordinate,MF1,MF2\nMF1," << gamma[0] << ',' << gamma[1]
                  << "\nMF2," << gamma[2] << ',' << gamma[3] << '\n';
        base_file.close();
        need(bool(base_file), "metafounder covariance write failed");
    }
    if (regression) {
        prediction_grid = output(stage/"prediction_grid.csv");
        curve_truth = output(stage/"true_genetic_curves.csv");
        prediction_grid << "prediction_id,animal,visit\n";
        curve_truth << "prediction_id,animal,trait,true_breeding_value\n";
    }
    if (paired_environment) {
        environment_levels = output(stage/"relationship_levels.csv");
        environment_relationship = output(stage/"relationship_covariance.csv");
        environment_levels << "animal\n";
        environment_relationship << "row,column,value\n";
    }
    ped << "animal,sire,dam\n";
    truth << "animal,trait,true_breeding_value\n";
    phenotypes << "record_id,animal,cohort,visit";
    if (weighted) phenotypes << ",contributor,contribution";
    if (regression) phenotypes << ",period,site_visit";
    if (spatial) phenotypes << ",trial,field,row,column";
    if (grouped) phenotypes << ",site";
    if (precision) {
        phenotypes << ",measurement_scale";
        for (const auto& trait : traits) phenotypes << ",precision_" << trait;
    }
    for (const auto& trait : traits) phenotypes << ',' << trait;
    phenotypes << '\n';

    V relationship_matrix(herd*herd);
    V genetic(herd*genetic_dimension), normal(genetic_dimension), residual(q), serial_state(q);
    V environment(genetic_dimension*(scope == "animal_period" ? periods : 1));
    V site_effects(site_visit ? visits*q : 0), basis(basis_count);
    V block_normal(block ? residual_dimension : 0), block_draw(block_normal.size());
    V paired_values(paired_environment ? herd*q : 0), precision_weights(precision ? q : 0);
    V group_fraction(groups ? herd : 0), base_fraction(meta ? herd : 0);
    V field_residuals(spatial ? visits*herd : 0);
    std::vector<U> field_plot(spatial ? visits*herd : 0);
    std::vector<std::pair<U,U>> plot_ranking(spatial ? herd : 0);
    std::vector<unsigned char> keep(q);
    auto draw_channels = [&](const V& lower, double* dest, const std::string& unit,
                             const char* domain, const std::vector<std::string>& labels) {
        const auto channels = labels.size();
        for (U t = 0; t < channels; ++t) normal[t] = breeding::stream(seed, unit, labels[t], domain).normal();
        for (U t = 0; t < channels; ++t) {
            double value = 0.;
            for (U k = 0; k <= t; ++k) value += lower[t+k*channels]*normal[k];
            need(std::isfinite(value), "nonfinite marker-free Gaussian draw");
            dest[t] = value;
        }
    };
    auto draw = [&](const V& lower, double* dest, const std::string& unit, const char* domain) {
        draw_channels(lower, dest, unit, domain, traits);
    };
    if (random_groups) {
        draw(group_factor, group_effects.data(), "G1", "marker_free_genetic_group");
        draw(group_factor, group_effects.data()+q, "G2", "marker_free_genetic_group");
    }
    if (meta) {
        V first_base(q), second_base(q);
        draw(genetic_factor, first_base.data(), "MF1", "marker_free_metafounder");
        draw(genetic_factor, second_base.data(), "MF2", "marker_free_metafounder");
        for (U t = 0; t < q; ++t) {
            base_effects[t] = base_factor[0]*first_base[t];
            base_effects[q+t] = base_factor[1]*first_base[t]+base_factor[3]*second_base[t];
        }
    }
    auto evaluate_curve = [&](const double* coefficients, U trait) {
        const auto* values = coefficients + trait*basis_count;
        return basis_count == 1 ? values[0] :
            std::inner_product(basis.begin(), basis.end(), values, 0.);
    };
    U occasions = 0, scalars = 0;
    for (U first = 0; first < n; first += herd) {
        if (spatial) {
            for (U visit = 0; visit < visits; ++visit) {
                const auto* trial = spatial_trials.data()+4*visit;
                const auto field_id = std::to_string(first/herd)+":"+std::to_string(visit);
                auto* field = field_residuals.data()+visit*herd;
                for (U i = 0; i < herd; ++i) {
                    const auto key = std::to_string(i);
                    field[i] = breeding::stream(seed, field_id, key, "marker_free_spatial_grid").normal();
                    plot_ranking[i] = {breeding::stream(seed, field_id, key, "marker_free_spatial_plot")(), i};
                }
                std::sort(plot_ranking.begin(), plot_ranking.end());
                for (U i = 0; i < herd; ++i) field_plot[visit*herd+plot_ranking[i].second] = i;
                const double wr = std::sqrt((1.-trial[2])*(1.+trial[2]));
                const double wc = std::sqrt((1.-trial[3])*(1.+trial[3]));
                for (U i = 0; i < herd; ++i)
                    if (i%field_rows != 0) field[i] = trial[2]*field[i-1]+wr*field[i];
                for (U i = 0; i < herd; ++i)
                    if (i >= field_rows) field[i] = trial[3]*field[i-field_rows]+wc*field[i];
                for (U i = 0; i < herd; ++i)
                    field[i] = std::sqrt(trial[0])*field[i] + std::sqrt(trial[1])*
                        breeding::stream(seed, field_id, std::to_string(i), "marker_free_spatial_nugget").normal();
            }
        }
        if (site_visit)
            for (U visit = 0; visit < visits; ++visit)
                draw(site_factor, site_effects.data()+visit*q,
                     std::to_string(first/herd)+":"+std::to_string(visit), "marker_free_site_visit");
        for (U i = 0; i < herd; ++i) {
            const auto animal = label(first+i);
            const U cohort = i/width;
            if (paired_environment) {
                auto* effect = paired_values.data()+i*q;
                draw(environment_factor, effect, animal, "marker_free_individual_environment");
                environment_levels << animal << '\n';
                environment_relationship << animal << ',' << animal << ",1\n";
                if (i < herd/2 && pair_correlation != 0.)
                    environment_relationship << label(first+i+herd/2) << ',' << animal << ',' << pair_correlation << '\n';
                if (i >= herd/2) {
                    const U partner = i-herd/2;
                    const auto* previous = paired_values.data()+partner*q;
                    for (U t = 0; t < q; ++t)
                        effect[t] = pair_correlation*previous[t] + pair_innovation*effect[t];
                }
            }
            auto* values = genetic.data()+i*genetic_dimension;
            draw_channels(genetic_factor, values, animal, "marker_free_genetic", coefficient_labels);
            U sire = herd, dam = herd;
            const auto group_for = [&](U side) { return ((first/herd+i/3)+side*(i%3==0))%2; };
            const auto base_for = [&](U side) { return ((first/herd+i/5)+side*(i%5==1))%2; };
            auto* row = relationship_matrix.data()+i*herd;
            row[i] = 1.;
            if (cohort > 0) {
                const U previous = (cohort-1)*width;
                auto parent = [&](const char* side) {
                    auto rng = breeding::stream(seed, animal, side, "marker_free_parent");
                    const U range = width/2;
                    const U threshold = (U{0}-range)%range;
                    U word;
                    do { word = rng(); } while (word < threshold);
                    return word%range;
                };
                sire = previous + parent("sire");
                dam = previous + width/2 + parent("dam");
                const auto* sire_row = relationship_matrix.data()+sire*herd;
                const auto* dam_row = relationship_matrix.data()+dam*herd;
                for (U j = 0; j < i; ++j) {
                    row[j] = .5*(sire_row[j]+dam_row[j]);
                    relationship_matrix[j*herd+i] = row[j];
                }
                row[i] += .5*sire_row[dam];
                if (groups) group_fraction[i] = .5*(group_fraction[sire]+group_fraction[dam]);
                const double variance = 1.-.25*(sire_row[sire]+dam_row[dam]);
                need(variance > 0., "degenerate pedigree Mendelian variance");
                const double scale = std::sqrt(variance);
                for (U t = 0; t < genetic_dimension; ++t)
                    values[t] = .5*(genetic[sire*genetic_dimension+t]+genetic[dam*genetic_dimension+t])+scale*values[t];
            } else {
                if (groups) group_fraction[i] = .5*(group_for(0)+group_for(1));
                if (meta) {
                    const U a = base_for(0), b = base_for(1);
                    const double f = .5*(a+b);
                    base_fraction[i] = f;
                    row[i] += .5*gamma[a*2+b];
                    for (U j = 0; j < i; ++j) {
                        const double g = base_fraction[j];
                        row[j] = relationship_matrix[j*herd+i] = (1.-f)*((1.-g)*gamma[0]+g*gamma[1])
                            + f*((1.-g)*gamma[2]+g*gamma[3]);
                    }
                    const double mendelian = std::sqrt(1.-.25*(gamma[a*2+a]+gamma[b*2+b]));
                    for (U t = 0; t < q; ++t)
                        values[t] = .5*(base_effects[a*q+t]+base_effects[b*q+t])+mendelian*values[t];
                } else {
                    for (U j = 0; j < i; ++j) row[j] = relationship_matrix[j*herd+i] = 0.;
                }
            }
            const auto parent_label = [&](U parent, U side) {
                if (parent != herd) return label(first+parent);
                return phantom ? "PG"+std::to_string(group_for(side)+1) : std::string("0");
            };
            ped << animal << ',' << parent_label(sire, 0) << ',' << parent_label(dam, 1) << '\n';
            if (groups && !phantom)
                group_assignments << animal << ',' << (sire == herd ? "G"+std::to_string(group_for(0)+1) : "")
                                  << ',' << (dam == herd ? "G"+std::to_string(group_for(1)+1) : "") << '\n';
            if (meta)
                base_assignments << animal << ',' << (sire == herd ? "MF"+std::to_string(base_for(0)+1) : "")
                                 << ',' << (dam == herd ? "MF"+std::to_string(base_for(1)+1) : "") << '\n';
        }
        for (U i = 0; i < herd; ++i) {
            const auto animal = label(first+i);
            if (export_relationship) {
                external_relationship << animal;
                for (U j = 0; j < n; ++j)
                    external_relationship << ',' << (j >= first && j-first < herd
                        ? relationship_matrix[i*herd+j-first] : 0.);
                external_relationship << '\n';
            }
            const U cohort = i/width;
            const auto* values = genetic.data()+i*genetic_dimension;
            const double fraction = groups ? group_fraction[i] : 0.;
            auto group_value = [&](U trait) {
                return group_effects[trait]*(1.-fraction)+group_effects[q+trait]*fraction;
            };
            for (U t = 0; t < q; ++t)
                truth << animal << ',' << traits[t] << ','
                      << (groups ? values[t*basis_count]+group_value(t) : values[t*basis_count]) << '\n';
            const bool observed_animal = selected.empty() || selected[first+i];
            if (!observed_animal && !regression) continue;
            if (paired_environment)
                std::copy_n(paired_values.data()+i*q, q, environment.data());
            else if (observed_animal && !environment_factor.empty())
                for (U period = 0; period < (scope == "animal_period" ? periods : 1); ++period)
                    draw_channels(environment_factor, environment.data()+period*genetic_dimension,
                                  scope == "animal_period" ? animal+":"+std::to_string(period) : animal,
                                  "marker_free_individual_environment", coefficient_labels);
            if (block && observed_animal) {
                for (U j = 0; j < residual_dimension; ++j) {
                    const auto unit = animal + ":" + std::to_string(j/q+1);
                    block_normal[j] = breeding::stream(seed, unit, traits[j%q], "marker_free_residual").normal();
                    double value = 0.;
                    for (U k = 0; k <= j; ++k)
                        value += residual_factor[j+k*residual_dimension]*block_normal[k];
                    need(std::isfinite(value), "nonfinite supplied residual block draw");
                    block_draw[j] = value;
                }
            }
            for (U visit = 0; visit < visits; ++visit) {
                const auto unit = animal + ":" + std::to_string(visit+1);
                const U period = visit % periods;
                if (regression) {
                    const double time = (static_cast<double>(visit+1)-center)/scale;
                    basis[0] = 1.;
                    basis[1] = time;
                    for (U k = 2; k < basis_count; ++k)
                        basis[k] = family == "legendre"
                            ? ((2.*k-1.)*time*basis[k-1]-(k-1.)*basis[k-2])/k : time*basis[k-1];
                    prediction_grid << unit << ',' << animal << ',' << visit+1 << '\n';
                    for (U t = 0; t < q; ++t)
                        curve_truth << unit << ',' << animal << ',' << traits[t] << ',' << evaluate_curve(values, t) << '\n';
                }
                if (!observed_animal) continue;
                for (U t = 0; t < q; ++t)
                    keep[t] = breeding::stream(seed, unit, traits[t], "marker_free_missing").uniform() >= missing;
                const bool present = std::any_of(keep.begin(), keep.end(), [](auto value) { return value != 0; });
                const bool site_two = visit%2 == 1;
                if (!spatial && !block && (present || serial))
                    draw(grouped ? (site_two ? residual_s2 : residual_s1) : residual_factor,
                         residual.data(), unit, "marker_free_residual");
                // Advance the latent residual even at wholly missing visits.
                if (serial) {
                    for (U t = 0; t < q; ++t)
                        serial_state[t] = visit == 0 ? residual[t]
                            : lag_one*serial_state[t] + innovation_scale*residual[t];
                }
                if (!present) continue;
                phenotypes << unit << ',' << animal << ',' << cohort << ',' << visit+1;
                const U contributor = weighted ? (i + 1 + visit%(herd-1)) % herd : 0;
                if (weighted)
                    phenotypes << ',' << label(first+contributor) << ',' << weights[visit+1];
                if (regression) phenotypes << ',' << period << ',' << first/herd << ':' << visit;
                const U plot = spatial ? field_plot[visit*herd+i] : 0;
                if (spatial)
                    phenotypes << ",T" << visit+1 << ',' << first/herd+1
                               << ',' << plot%field_rows+1 << ',' << plot/field_rows+1;
                if (grouped) phenotypes << (site_two ? ",S2" : ",S1");
                double measurement = 0.;
                if (precision) {
                    const auto scale_stream = "marker_free_measurement_scale";
                    const double scale = measurement_range[0] + (measurement_range[1]-measurement_range[0]) *
                        breeding::stream(seed, unit, "scale", scale_stream).uniform();
                    measurement = std::sqrt(scale) * breeding::stream(seed, unit, "error", "marker_free_measurement").normal();
                    phenotypes << ',' << scale;
                    for (U t = 0; t < q; ++t) {
                        precision_weights[t] = weight_range[0] + (weight_range[1]-weight_range[0]) *
                            breeding::stream(seed, unit, traits[t], "marker_free_precision").uniform();
                        phenotypes << ',' << precision_weights[t];
                    }
                }
                for (U t = 0; t < q; ++t) {
                    phenotypes << ',';
                    if (keep[t]) {
                        double noise = block ? block_draw[visit*q+t] : (serial ? serial_state[t] : residual[t]);
                        if (spatial) noise = field_residuals[visit*herd+plot];
                        if (precision)
                            noise = noise/std::sqrt(precision_weights[t]) + measurement*measurement_loadings[t];
                        double genetic_value = evaluate_curve(values, t);
                        if (groups) genetic_value += group_value(t);
                        if (weighted)
                            genetic_value = weights[0]*genetic_value + weights[visit+1]*
                                evaluate_curve(genetic.data()+contributor*genetic_dimension, t);
                        const auto* permanent = environment.data()+(scope == "animal_period" ? period*genetic_dimension : 0);
                        double phenotype = environment_factor.empty() ? genetic_value+noise
                            : genetic_value+evaluate_curve(permanent, t)+noise;
                        if (site_visit) phenotype += site_effects[visit*q+t];
                        need(std::isfinite(phenotype), "nonfinite marker-free phenotype");
                        phenotypes << phenotype;
                        ++scalars;
                    } else phenotypes << "NA";
                }
                phenotypes << '\n';
                ++occasions;
            }
        }
    }
    need(occasions > 0, "all marker-free phenotypes are missing");
    ped.close();
    truth.close();
    phenotypes.close();
    need(bool(ped) && bool(truth) && bool(phenotypes), "marker-free data write failed");
    if (paired_environment) {
        environment_levels.close();
        environment_relationship.close();
        need(bool(environment_levels) && bool(environment_relationship), "paired relationship write failed");
    }
    if (regression) {
        prediction_grid.close();
        curve_truth.close();
        need(bool(prediction_grid) && bool(curve_truth), "regression truth write failed");
    }
    if (groups && !phantom) {
        group_assignments.close();
        need(bool(group_assignments), "group assignments write failed");
    }
    if (meta) {
        base_assignments.close();
        need(bool(base_assignments), "metafounder assignments write failed");
    }
    if (export_relationship) {
        external_relationship.close();
        need(bool(external_relationship), "external relationship write failed");
    }
    auto report = output(stage/"simulation.json");
    report << "{\n  \"format\": \"gsim.marker_free/v1\",\n  \"relationship\": "
           << std::quoted(relationship) << ",\n  \"seed\": " << seed
           << ",\n  \"animals\": " << n << ",\n  \"phenotyped\": " << observed
           << ",\n  \"traits\": " << q << ",\n  \"records_per_individual\": " << visits
           << ",\n  \"observation_units\": " << occasions << ",\n  \"observed_scalars\": " << scalars
           << ",\n  \"genotyped\": 0,\n  \"markers\": 0";
    if (serial)
        report << ",\n  \"serial_residual\": {\"type\": " << std::quoted(serial_type)
               << ", \"parameter\": " << serial_parameter << ", \"lag_one\": " << lag_one << '}';
    if (block) report << ",\n  \"residual_structure\": \"supplied_blocks\"";
    report << ",\n  \"files_fnv1a64\": {";
    std::vector<std::string> files{"pedigree.csv", "true_breeding_values.csv", "phenotypes.csv"};
    if (paired_environment) {
        files.push_back("relationship_levels.csv");
        files.push_back("relationship_covariance.csv");
    }
    if (regression) {
        files.push_back("prediction_grid.csv");
        files.push_back("true_genetic_curves.csv");
    }
    if (groups && !phantom) files.push_back("group_assignments.csv");
    if (meta) {
        files.push_back("base_assignments.csv");
        files.push_back("base_covariance.csv");
    }
    if (export_relationship) files.push_back("external_relationship.csv");
    bool first_file = true;
    for (const auto& name : files) {
        report << (first_file ? "\n" : ",\n") << "    " << std::quoted(name) << ": "
               << std::quoted(std::to_string(checksum(stage/name)));
        first_file = false;
    }
    report << "\n  }\n}\n";
    report.close();
    need(bool(report), "marker-free simulation manifest write failed");
    publish_simulation(stage, out);
}
}
void simulate_recipe(const std::string& wire,const std::string& destination){
 if(wire.rfind("GSIM_GAUSSIAN 1",0)==0){simulate_gaussian_recipe(wire,destination);return;}
 std::istringstream config(wire);config.imbue(std::locale::classic());std::string magic;std::getline(config,magic);if(!magic.empty()&&magic.back()=='\r')magic.pop_back();need(magic=="GSIM_SIMULATION 1" || magic=="GSIM_MARKER_FREE 1" || magic=="GSIM_CROSSES 1","unsupported simulation wire version");
 std::map<std::string,std::string> c;std::string key,value;while(config>>key){need(bool(config>>std::quoted(value)),"malformed simulation setting");need(c.emplace(key,value).second,"duplicate simulation setting");}need(config.eof(),"malformed simulation settings");
 if(magic=="GSIM_MARKER_FREE 1"){simulate_marker_free(c,destination);return;}
 if(magic=="GSIM_CROSSES 1"){simulate_crosses(c,destination);return;}
 const std::set<std::string> allowed{"pedigree","variants","founders","effects","traits","seed","genotyped","phenotyped","records_per_individual","visits","missing_rate","residual_covariance","individual_environment_covariance","maximum_memory_bytes","export_truth_phases"};for(const auto&kv:c)need(allowed.count(kv.first),"unknown simulation setting: "+kv.first);
 for(auto k:{"pedigree","variants","founders","effects","traits"})need(c.count(k),std::string("missing simulation setting: ")+k);
 auto get=[&](const char*k,const char*d){return c.count(k)?c.at(k):std::string(d);};
 auto traits=words(c.at("traits"));U q=traits.size();need(q>0&&q<=64,"workflow supports 1..64 traits");std::set<std::string> distinct;for(auto&t:traits)need(distinct.insert(id(t)).second,"duplicate trait");
 need(!(c.count("records_per_individual")&&c.count("visits")),"specify records_per_individual or legacy visits, not both");
 U seed=count(get("seed","1")),visits=count(c.count("records_per_individual")?c.at("records_per_individual"):get("visits","1")),budget=count(get("maximum_memory_bytes","4294967296"));need(seed<=9007199254740981ULL&&visits>0,"invalid workflow seed or records_per_individual");double missing=real(get("missing_rate","0"));need(missing>=0&&missing<1,"missing_rate must be in [0,1)");
 std::map<std::string,U> input_identity;for(auto k:{"pedigree","variants","founders","effects"})input_identity[k]=checksum(c.at(k));
 auto pedigree=metadata::ValidatedSampleMetadata::read_fam(c.at("pedigree"));const auto& pop=pedigree.records();U n=pop.size();auto variants=metadata::ValidatedVariantMetadata::read_bim(c.at("variants"));U m=variants.size();need(n>0&&m>0,"empty simulation domain");
 U ng=c.count("genotyped")?count(c.at("genotyped")):n,np=c.count("phenotyped")?count(c.at("phenotyped")):n;need(ng>0&&ng<=n&&np>0&&np<=n,"selection count out of range");
 long double bytes=16.L*((n+63)/64)*m+16.L*q*n+16.L*q*m+16.L*ng*std::min<U>(m,128)+256.L*n;
 const bool has_environment = c.count("individual_environment_covariance") != 0;
 if (has_environment) bytes += 8.L*q*n + 16.L*q*q;
 need(bytes<=budget,"simulation working-memory admission exceeds maximum_memory_bytes");need(n<=std::numeric_limits<std::size_t>::max()/q&&m<=std::numeric_limits<std::size_t>::max()/q,"simulation extent overflow");
 V covariance(q*q,0);for(U t=0;t<q;++t)covariance[t*q+t]=1;
 if(c.count("residual_covariance")){auto w=words(c.at("residual_covariance"));need(w.size()==q*q,"residual covariance extent");for(U i=0;i<w.size();++i)covariance[i]=real(w[i]);}V L=factor(covariance,q);
 V environment_covariance;
 if (has_environment) {
  const auto entries = words(c.at("individual_environment_covariance"));
  need(entries.size() == q*q, "individual environment covariance extent");
  for (const auto& entry : entries) environment_covariance.push_back(real(entry));
 }
 const V environment_factor = has_environment ? factor(environment_covariance,q) : V{};
 std::map<std::string,U> index;std::vector<U> sire(n,n),dam(n,n);for(U i=0;i<n;++i){id(pop[i].individual_id);need(index.emplace(pop[i].individual_id,i).second,"duplicate animal ID");}
 for(U i=0;i<n;++i){for(auto pair:{std::make_pair(pop[i].paternal_id,&sire[i]),std::make_pair(pop[i].maternal_id,&dam[i])})if(pair.first!="0"){need(index.count(pair.first)&&index.at(pair.first)<i,"workflow pedigree must be parent-first with both parents recorded");*pair.second=index.at(pair.first);}need((sire[i]==n)==(dam[i]==n),"workflow requires zero or two known parents");}
 V positions(m);std::set<std::string> marker_ids;auto chromosome=variants.records()[0].chromosome;
 for(U j=0;j<m;++j){const auto&v=variants.records()[j];id(v.marker_id);need(marker_ids.insert(v.marker_id).second,"duplicate marker");need(v.chromosome==chromosome,"initial workflow supports one chromosome");positions[j]=v.genetic_distance_cm*.01;need(j==0||positions[j]>=positions[j-1],"map must be nondecreasing");}
 PhasedHaplotypeMatrix h1(n,m),h2(n,m);std::set<U> supplied;std::ifstream founders(c.at("founders"));need(bool(founders),"cannot read founder phases");std::string animal,a,b;
 while(founders>>animal){need(bool(founders>>a>>b),"truncated founder phase row");need(index.count(animal),"unknown founder");U i=index.at(animal);need(sire[i]==n&&supplied.insert(i).second&&a.size()==m&&b.size()==m,"invalid founder phase row");for(U j=0;j<m;++j){need((a[j]=='0'||a[j]=='1')&&(b[j]=='0'||b[j]=='1'),"founder phases must be 0/1");h1.set_allele(i,j,a[j]-'0');h2.set_allele(i,j,b[j]-'0');}}need(founders.eof(),"truncated founder phases");for(U i=0;i<n;++i)if(sire[i]==n)need(supplied.count(i),"founder phases missing");
 for(U i=0;i<n;++i)if(sire[i]!=n){for(int side=1;side<=2;++side){auto e=meiosis::draw_events_raw(positions.data(),m,seed,breeding::hash(pop[i].individual_id),breeding::hash(chromosome),side);std::vector<U> boundaries;for(double at:e.crossovers)boundaries.push_back(std::lower_bound(positions.begin(),positions.end(),at)-positions.begin());(side==1?h1:h2).make_gamete(i,h1,h2,side==1?sire[i]:dam[i],e.starting_haplotype-1,boundaries.data(),boundaries.size());}}
 V effects(m*q);std::ifstream ef(c.at("effects"));need(bool(ef),"cannot read marker effects");for(U j=0;j<m;++j){std::string name;ef>>name;need(bool(ef)&&name==variants.records()[j].marker_id,"marker effect order mismatch");for(U t=0;t<q;++t){ef>>effects[j+t*m];need(bool(ef)&&std::isfinite(effects[j+t*m]),"nonfinite/absent marker effect");}}ef>>std::ws;need(ef.eof(),"extra marker effects");
 V centers(m,0),genetic(n*q,0);U founder_count=supplied.size();for(U j=0;j<m;++j){for(U i:supplied)centers[j]+=h1.allele(i,j)+h2.allele(i,j);centers[j]/=founder_count;for(U i=0;i<n;++i)for(U t=0;t<q;++t)genetic[i+t*n]+=(h1.allele(i,j)+h2.allele(i,j)-centers[j])*effects[j+t*m];}
 auto selected=sample(pop,ng,seed+1),observed=sample(pop,np,seed+2);std::sort(selected.begin(),selected.end());
 fs::path out=fs::absolute(destination).lexically_normal(),stage=out.string()+".staging";need(!fs::exists(out)&&!fs::exists(stage),"preserve existing simulation output/staging directory");need(fs::is_directory(out.parent_path()),"simulation output parent must exist");fs::create_directory(stage);
 if(c.count("export_truth_phases")) {
  need(c.at("export_truth_phases")=="0" || c.at("export_truth_phases")=="1","invalid export_truth_phases");
  if(c.at("export_truth_phases")=="1") {
   auto f=output(stage/"truth_phase_pairs.u8");
   for(U j=0;j<m;++j)for(U i=0;i<n;++i)f.put(char(h1.allele(i,j)+2*h2.allele(i,j)));
   f.close();need(bool(f),"truth phase export failed");
  }
 }
 // Existing packed BED writer; never materialize the dense genotype matrix.
 PhasedBedSink sink((stage/"genotypes.bed").string(),ng,false,128);
 for(U first=0;first<m;first+=128){U width=std::min<U>(128,m-first);PhasedHaplotypeMatrix a(ng,width),b(ng,width);for(U j=0;j<width;++j)for(U k=0;k<ng;++k){a.set_allele(k,j,h1.allele(selected[k],first+j));b.set_allele(k,j,h2.allele(selected[k],first+j));}sink.append(a,b);}sink.finalize();(void)variants.write_bim((stage/"genotypes.bim").string(),false);
 std::vector<metadata::SimulationSampleMetadata> chosen;for(U i:selected)chosen.push_back(pop[i]);(void)metadata::ValidatedSampleMetadata(chosen,true).write_fam((stage/"genotypes.fam").string(),false);
 auto ped=output(stage/"pedigree.csv");ped<<"animal,sire,dam\n";for(const auto&p:pop)ped<<p.individual_id<<','<<p.paternal_id<<','<<p.maternal_id<<'\n';ped.close();need(bool(ped),"pedigree write failed");
 auto truth=output(stage/"true_breeding_values.csv");truth<<"animal,trait,true_breeding_value\n";for(U i=0;i<n;++i)for(U t=0;t<q;++t)truth<<pop[i].individual_id<<','<<traits[t]<<','<<genetic[i+t*n]<<'\n';truth.close();need(bool(truth),"truth write failed");
 V environment;
 if (has_environment) {
  environment.assign(n*q,0.);
  auto individual_truth = output(stage/"true_individual_environment.csv");
  individual_truth << "animal,trait,true_individual_environment\n";
  for (U i=0;i<n;++i) {
   const auto& animal_id = pop[i].individual_id;
   for (U j=0;j<q;++j) {
    auto stream = breeding::stream(seed,animal_id,traits[j],"marker_individual_environment");
    const double draw = stream.normal();
    for (U t=0;t<q;++t) environment[i+t*n] += environment_factor[t+j*q]*draw;
   }
   for (U t=0;t<q;++t)
    individual_truth << animal_id << ',' << traits[t] << ',' << environment[i+t*n] << '\n';
  }
  individual_truth.close();
  need(bool(individual_truth),"individual environment truth write failed");
 }
 auto values=output(stage/"phenotypes.csv"),record=output(stage/"record_truth.csv");
 values << "record_id,animal";
 for (const auto& trait : traits) values << ',' << trait;
 values << '\n';
 record << "record_id,animal,trait,genetic";
 if (has_environment) record << ",individual_environment";
 record << ",residual,phenotype,observed\n";
 U blocks=0,scalars=0;
 for (U i : observed) {
  for (U visit=0;visit<visits;++visit) {
   const auto unit=pop[i].individual_id+":"+std::to_string(visit+1);
   std::vector<bool> keep(q);
   V residual(q,0);
   for (U t=0;t<q;++t) {
    keep[t]=breeding::stream(seed+4,unit,traits[t],"missingness").uniform()>=missing;
    for (U j=0;j<q;++j) {
     auto noise=breeding::stream(seed+3,unit,traits[j],"residual");
     residual[t]+=L[t+j*q]*noise.normal();
    }
   }
   const bool any=std::any_of(keep.begin(),keep.end(),[](bool x){return x;});
   if (any) {
    values << unit << ',' << pop[i].individual_id;
    ++blocks;
   }
   for (U t=0;t<q;++t) {
    double y=genetic[i+t*n]+residual[t];
    if (has_environment) y+=environment[i+t*n];
    need(std::isfinite(y),"nonfinite phenotype");
    record << unit << ',' << pop[i].individual_id << ',' << traits[t] << ',' << genetic[i+t*n];
    if (has_environment) record << ',' << environment[i+t*n];
    record << ',' << residual[t] << ',' << y << ',' << (keep[t]?1:0) << '\n';
    if (any) {
     values << ',';
     if (keep[t]) { values << y; ++scalars; }
     else values << "NA";
    }
   }
   if (any) values << '\n';
  }
 }
 need(blocks>0,"all phenotypes missing");values.close();record.close();need(bool(values)&&bool(record),"record write failed");
 auto settings=output(stage/"effective_settings.json");settings<<"{\n  \"schema\": \"gsim.simulation/v1\",\n  \"seed\": "<<seed<<",\n  \"genotyped\": "<<ng<<",\n  \"phenotyped\": "<<np<<",\n  \"records_per_individual\": "<<visits<<",\n  \"visits\": "<<visits<<",\n  \"missing_rate\": "<<missing<<",\n  \"maximum_memory_bytes\": "<<budget<<",\n  \"traits\": [";for(U t=0;t<q;++t){if(t)settings<<',';settings<<std::quoted(traits[t]);}settings<<"],\n  \"residual_covariance_row_major\": [";for(U i=0;i<q*q;++i){if(i)settings<<',';settings<<covariance[i];}settings << ']';
 if (has_environment) {
  settings << ",\n  \"individual_environment_covariance_row_major\": [";
  for (U i=0;i<q*q;++i) {
   if (i) settings << ',';
   settings << environment_covariance[i];
  }
  settings << ']';
 }
 settings<<"\n}\n";settings.close();need(bool(settings),"settings write failed");
 auto manifest=output(stage/"simulation.json");manifest<<"{\n  \"format\": \"gsim.simulation/v1\",\n  \"seed\": "<<seed<<",\n  \"animals\": "<<n<<",\n  \"genotyped\": "<<ng<<",\n  \"markers\": "<<m<<",\n  \"traits\": "<<q<<",\n  \"observation_units\": "<<blocks<<",\n  \"observed_scalars\": "<<scalars<<",\n  \"records_per_individual\": "<<visits<<",\n  \"visits\": "<<visits<<",\n  \"missing_rate\": "<<missing<<",\n  \"maximum_memory_bytes\": "<<budget<<",\n  \"rng\": \"existing identity-keyed SplitMix64 streams and meiosis event sampler\",\n  \"qualification\": \"Frozen pedigree/founder/effect workload; correlated Gaussian residuals. Marker-derived truth, not an exact Gaussian H draw or variance-recovery qualification.\",\n  \"files_fnv1a64\": {";
 bool first=true;for(auto name:{"genotypes.bed","genotypes.bim","genotypes.fam","pedigree.csv","true_breeding_values.csv","phenotypes.csv","record_truth.csv","effective_settings.json"}){if(!first)manifest<<',';first=false;manifest<<'\n'<<"    "<<std::quoted(name)<<": "<<std::quoted(std::to_string(checksum(stage/name)));}if (has_environment)
  manifest << ",\n    \"true_individual_environment.csv\": "
           << std::quoted(std::to_string(checksum(stage/"true_individual_environment.csv")));
 manifest<<"\n  },\n  \"inputs_fnv1a64\": {";first=true;for(auto k:{"pedigree","variants","founders","effects"}){if(!first)manifest<<',';first=false;manifest<<'\n'<<"    "<<std::quoted(k)<<": "<<std::quoted(std::to_string(checksum(c.at(k))));}manifest<<"\n  }\n}\n";manifest.close();need(bool(manifest),"manifest write failed");for(auto k:{"pedigree","variants","founders","effects"})need(input_identity.at(k)==checksum(c.at(k)),"simulation input changed during reading");fs::rename(stage,out);
}
}
