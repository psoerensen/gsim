// Bounded standalone regression for the shared HAP reader/writer.
#include "hap_storage.h"
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <stdexcept>
#include <vector>
using namespace gsim::native;
namespace fs = std::filesystem;
void require(bool ok) { if (!ok) throw std::runtime_error("HAP I/O regression failed"); }
std::vector<char> bytes(const fs::path& p) {
    std::ifstream in(p, std::ios::binary);
    return {std::istreambuf_iterator<char>(in), {}};
}
std::uint64_t value(std::uint64_t marker, std::uint64_t word, int phase) {
    return (0x123456789abcdef0ULL * (marker + 1)) ^
           (0xfedcba9876543210ULL * (word + 1)) ^ static_cast<std::uint64_t>(phase);
}
PhasedHaplotypeMatrix panel(std::uint64_t n, std::uint64_t m, int phase,
                            std::uint64_t offset = 0) {
    PhasedHaplotypeMatrix out(n, m);
    for (std::uint64_t j = 0; j < m; ++j)
        for (std::uint64_t w = 0; w < out.words_per_marker(); ++w) {
            auto v = value(j, offset / 64 + w, phase);
            if (w + 1 == out.words_per_marker() && n % 64)
                v &= (std::uint64_t{1} << (n % 64)) - 1;
            out.set_word(j, w, v);
        }
    return out;
}
void check(const fs::path& root, std::uint64_t n, std::uint64_t m, std::uint64_t batch, std::uint64_t budget = 0u) {
    auto h1 = panel(n,m,1), h2 = panel(n,m,2);
    const auto full = root / "full.hap", batched = root / "batched.hap";
    { PhasedHapSink sink(full.string(),n,true,budget); sink.append(h1,h2); sink.finalize(); require(sink.peak_staging_bytes()==0); }
    { PhasedHapSink sink(batched.string(),n,true,budget); sink.begin_chromosome(m);
      for (std::uint64_t first = 0; first < n; first += batch) {
          auto count = std::min(batch,n-first);
          auto a = panel(count,m,1,first), b = panel(count,m,2,first);
          sink.write_batch(a,b,first);
      } sink.finalize();
      const auto expected = budget >= 2*h1.storage_bytes() ? 2*h1.storage_bytes() : 0u;
      require(sink.peak_staging_bytes()==expected);
      require(sink.staged_chromosome_count()==(expected ? 1u : 0u)); }
    const auto actual = bytes(full);
    require(actual == bytes(batched));
    require(actual.size() == 64 + 2*h1.storage_bytes() + 48);
    // Independent little-endian payload oracle, including final-word padding.
    std::size_t at = 64;
    for (int phase : {1,2}) for (std::uint64_t j=0;j<m;++j)
        for (std::uint64_t w=0;w<h1.words_per_marker();++w) {
            auto v=value(j,w,phase);
            if(w+1==h1.words_per_marker() && n%64) v&=(std::uint64_t{1}<<(n%64))-1;
            for(unsigned k=0;k<8;++k) require(static_cast<unsigned char>(actual[at++])==((v>>(8*k))&255));
        }
    auto loaded=PhasedHapReader(full.string()).load_chromosome(0);
    for(std::uint64_t j=0;j<m;++j) for(std::uint64_t w=0;w<h1.words_per_marker();++w) {
        require(loaded.first.word(j,w)==h1.word(j,w));
        require(loaded.second.word(j,w)==h2.word(j,w));
    }
    // A validated reader must still reject a file truncated before loading.
    PhasedHapReader reader(full.string());
    fs::resize_file(full,65);
    bool rejected=false; try { reader.load_chromosome(0); } catch(const std::exception&) { rejected=true; }
    require(rejected);
}
void mixed_chromosomes(const fs::path& root) {
    for (std::uint64_t budget : {0u,240000u}) {
        PhasedHapSink sink((root/(budget ? "mixed-staged.hap" : "mixed-direct.hap")).string(),131,true,budget);
        for (std::uint64_t m : {5000u,5001u}) {
            sink.begin_chromosome(m);
            for (std::uint64_t first : {0u,64u,128u}) {
                auto count=std::min<std::uint64_t>(64,131-first);
                auto a=panel(count,m,1,first),b=panel(count,m,2,first);
                sink.write_batch(a,b,first);
            }
        }
        auto a=panel(131,1,1),b=panel(131,1,2);
        sink.append(a,b); sink.finalize();
        require(sink.peak_staging_bytes()==(budget ? 240000u : 0u));
        require(sink.staged_chromosome_count()==(budget ? 1u : 0u));
    }
    require(bytes(root/"mixed-staged.hap")==bytes(root/"mixed-direct.hap"));
}
int main(int argc,char**argv) { try {
    require(argc==2); fs::path root=argv[1]; fs::create_directories(root);
    mixed_chromosomes(root);
    check(root,131,5000,64); // blocks cross marker boundaries; partial final batch
    check(root,524353,3,524288); // marker ranges exceed the 64 KiB buffer
    check(root,131,5000,64,240000); // exact cap: stage the chromosome
    check(root,131,5000,64,239999); // one byte short: positional fallback
    check(root,524353,3,524288,1000000); // staging above block size
    auto h=panel(65,2,1); const auto failed=root/"failed.hap";
    { PhasedHapSink sink(failed.string(),65,false); sink.begin_chromosome(2);
      bool rejected=false; try { sink.write_batch(h,h,64); } catch(const std::exception&) { rejected=true; }
      require(rejected); require(sink.state()==HapSinkState::failed); }
    require(!fs::exists(failed));
    const auto incomplete=root/"incomplete.hap";
    { PhasedHapSink sink(incomplete.string(),128,false,1024); sink.begin_chromosome(2);
      auto partial=panel(64,2,1); sink.write_batch(partial,partial,0);
      bool rejected=false; try { sink.finalize(); } catch(const std::exception&) { rejected=true; }
      require(rejected); require(sink.state()==HapSinkState::failed); }
    require(!fs::exists(incomplete));
    const auto next=root/"incomplete-next.hap";
    { PhasedHapSink sink(next.string(),128,false,1024); sink.begin_chromosome(2);
      auto partial=panel(64,2,1); sink.write_batch(partial,partial,0);
      bool rejected=false; try { sink.begin_chromosome(3); } catch(const std::exception&) { rejected=true; }
      require(rejected); require(sink.state()==HapSinkState::failed); }
    require(!fs::exists(next));
    std::cout << "shared HAP block I/O: passed\n";
    return 0;
} catch(const std::exception&e) { std::cerr<<e.what()<<'\n'; return 1; } }