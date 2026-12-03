#pragma once
#include "meiosis_core.h"
#include "packed_chromosome.h"

namespace gsim::native {
// No R objects or APIs: both adapters use the existing event/RNG/packed kernel.
inline void validate_pedigree_map(const double* positions, std::uint64_t markers) {
    if (!positions || !markers) throw std::runtime_error("empty pedigree map");
    for (std::uint64_t j=0;j<markers;++j)
        if (!std::isfinite(positions[j]) || (j && positions[j]<positions[j-1]))
            throw std::runtime_error("pedigree map must be finite and nondecreasing");
}
inline void validate_pedigree_parents(const std::vector<std::uint64_t>& sire,
                                     const std::vector<std::uint64_t>& dam) {
    const auto n=sire.size();
    if (!n || dam.size()!=n) throw std::runtime_error("pedigree parent dimensions differ");
    for (std::size_t i=0;i<n;++i)
        if ((sire[i]==n)!=(dam[i]==n) ||
            (sire[i]!=n && (sire[i]>=i || dam[i]>=i)))
            throw std::runtime_error("pedigree requires zero or two earlier parents");
}
inline void transmit_pedigree_gamete(PhasedHaplotypeMatrix& h1, PhasedHaplotypeMatrix& h2,
    std::uint64_t child, std::uint64_t parent, const double* positions,
    std::uint64_t seed, std::uint64_t animal_hash, std::uint64_t chromosome_hash, int side) {
    const auto m=h1.marker_count();
    auto events=meiosis::draw_events_raw(positions,m,seed,animal_hash,chromosome_hash,side);
    std::vector<std::uint64_t> boundaries;
    boundaries.reserve(events.crossovers.size());
    for (double at:events.crossovers)
        boundaries.push_back(std::lower_bound(positions,positions+m,at)-positions);
    (side==1 ? h1 : h2).make_gamete(child,h1,h2,parent,events.starting_haplotype-1,
        boundaries.empty()?nullptr:boundaries.data(),boundaries.size());
}
inline void inherit_pedigree(PhasedHaplotypeMatrix& h1, PhasedHaplotypeMatrix& h2,
    const std::vector<std::uint64_t>& sire, const std::vector<std::uint64_t>& dam,
    const std::vector<std::uint64_t>& animal_hashes, const double* positions,
    std::uint64_t seed, std::uint64_t chromosome_hash, void (*check_interrupt)() = nullptr) {
    const auto n=h1.individual_count();
    if (h2.individual_count()!=n || h2.marker_count()!=h1.marker_count() ||
        sire.size()!=n || animal_hashes.size()!=n)
        throw std::runtime_error("pedigree packed/input dimensions differ");
    validate_pedigree_map(positions,h1.marker_count());
    validate_pedigree_parents(sire,dam);
    for (std::uint64_t i=0;i<n;++i) {
        if (check_interrupt && i % 1024u == 0u) check_interrupt();
        if(sire[i]==n) continue;
        transmit_pedigree_gamete(h1,h2,i,sire[i],positions,seed,animal_hashes[i],chromosome_hash,1);
        transmit_pedigree_gamete(h1,h2,i,dam[i],positions,seed,animal_hashes[i],chromosome_hash,2);
    }
}
} // namespace gsim::native