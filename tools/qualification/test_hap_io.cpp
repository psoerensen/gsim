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
void check(const fs::path& root, std::uint64_t n, std::uint64_t m, std::uint64_t batch) {
    auto h1 = panel(n,m,1), h2 = panel(n,m,2);
    const auto full = root / "full.hap", batched = root / "batched.hap";
    { PhasedHapSink sink(full.string(),n,true); sink.append(h1,h2); sink.finalize(); }
    { PhasedHapSink sink(batched.string(),n,true); sink.begin_chromosome(m);
      for (std::uint64_t first = 0; first < n; first += batch) {
          auto count = std::min(batch,n-first);
          auto a = panel(count,m,1,first), b = panel(count,m,2,first);
          sink.write_batch(a,b,first);
      } sink.finalize(); }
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
int main(int argc,char**argv) { try {
    require(argc==2); fs::path root=argv[1]; fs::create_directories(root);
    check(root,131,5000,64); // blocks cross marker boundaries; partial final batch
    check(root,524353,3,524288); // marker ranges exceed the 64 KiB buffer
    auto h=panel(65,2,1); const auto failed=root/"failed.hap";
    { PhasedHapSink sink(failed.string(),65,false); sink.begin_chromosome(2);
      bool rejected=false; try { sink.write_batch(h,h,64); } catch(const std::exception&) { rejected=true; }
      require(rejected); require(sink.state()==HapSinkState::failed); }
    require(!fs::exists(failed));
    const auto incomplete=root/"incomplete.hap";
    { PhasedHapSink sink(incomplete.string(),128,false); sink.begin_chromosome(2);
      auto partial=panel(64,2,1); sink.write_batch(partial,partial,0);
      bool rejected=false; try { sink.finalize(); } catch(const std::exception&) { rejected=true; }
      require(rejected); require(sink.state()==HapSinkState::failed); }
    require(!fs::exists(incomplete));
    const auto next=root/"incomplete-next.hap";
    { PhasedHapSink sink(next.string(),128,false); sink.begin_chromosome(2);
      auto partial=panel(64,2,1); sink.write_batch(partial,partial,0);
      bool rejected=false; try { sink.begin_chromosome(3); } catch(const std::exception&) { rejected=true; }
      require(rejected); require(sink.state()==HapSinkState::failed); }
    require(!fs::exists(next));
    std::cout << "shared HAP block I/O: passed\n";
    return 0;
} catch(const std::exception&e) { std::cerr<<e.what()<<'\n'; return 1; } }