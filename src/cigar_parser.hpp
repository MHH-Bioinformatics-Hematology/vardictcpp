#pragma once
#include <map>
#include <unordered_map>
#include <string>
#include <set>
#include <stdexcept>
#include <htslib/sam.h>
#include <htslib/bgzf.h>
#include "config.hpp"
#include "region.hpp"
#include "reference.hpp"
#include "variation.hpp"
#include "posmap.hpp"

namespace vardict {

// Reusable BAM handle: opens the file, loads the index, and reads the header ONCE, then serves many
// per-region iterator queries. VarDictJava (htsjdk) keeps a single SamReader open for the whole run;
// the previous port re-ran sam_open/sam_index_load/sam_hdr_read for every region, so loading and
// parsing the (potentially large) .bai on each of ~20k regions dominated the wall time. One per worker
// thread — htslib file/index/header handles are not shared across threads.
class BamReader {
public:
    explicit BamReader(const std::string& bamPath) : path_(bamPath) {
        fp_ = sam_open(bamPath.c_str(), "r");
        if (!fp_) throw std::runtime_error("cannot open BAM " + bamPath);
        // Keep the last few MB of decompressed BGZF blocks: consecutive (sorted, often overlapping or
        // adjacent) regions re-seek into the same blocks, which would otherwise be inflated again for
        // every region. Output is unaffected; costs <= 8 MB per reader.
        if (fp_->format.compression == bgzf && fp_->fp.bgzf) bgzf_set_cache_size(fp_->fp.bgzf, 8 << 20);
        idx_ = sam_index_load(fp_, bamPath.c_str());
        if (!idx_) throw std::runtime_error("cannot load BAM index for " + bamPath + " (run `samtools index`)");
        hdr_ = sam_hdr_read(fp_);
        if (!hdr_) throw std::runtime_error("cannot read BAM header");
    }
    ~BamReader() {
        if (hdr_) bam_hdr_destroy(hdr_);
        if (idx_) hts_idx_destroy(idx_);
        if (fp_) sam_close(fp_);
    }
    BamReader(const BamReader&) = delete;
    BamReader& operator=(const BamReader&) = delete;
    const std::string& path() const { return path_; }
    samFile*    fp()  const { return fp_; }
    hts_idx_t*  idx() const { return idx_; }
    bam_hdr_t*  hdr() const { return hdr_; }
    // Whether the BAM header knows a reference named `name` (catches chromosome-naming mismatches).
    bool hasContig(const std::string& name) const { return bam_name2id(hdr_, name.c_str()) >= 0; }
private:
    std::string path_;
    samFile*   fp_  = nullptr;
    hts_idx_t* idx_ = nullptr;
    bam_hdr_t* hdr_ = nullptr;
};

// Per-region variation data (mirrors data/scopedata/VariationData.java, counting subset).
struct VariationData {
    // These position-keyed maps are only ever accessed by key (never iterated in ascending order), or
    // are collected and std::sort'ed into a total order before use, so an unordered_map is byte-identical
    // and removes red-black-tree descents from the per-base counting hotpath. nonInsertionVariants
    // drives the emit order, so ToVarsBuilder sorts its keys ascending at the two output sites.
    PosMap<VarMap> nonInsertionVariants; // position -> allele -> Variation
    PosMap<VarMap> insertionVariants;    // position -> "+SEQ" -> Variation
    PosMap<int>    refCoverage;          // position -> total coverage
    PosMap<std::map<std::string,int>> mnp; // position -> MNV description -> count
    PosMap<std::map<std::string,int>> positionToInsertionCount; // pos -> "+SEQ" -> count
    PosMap<std::map<std::string,int>> positionToDeletionCount;  // pos -> "-N" -> count
    std::map<int, Sclip> softClips5End;         // 5' soft-clip consensus per position
    std::map<int, Sclip> softClips3End;         // 3' soft-clip consensus per position
    // Structural-variant clusters (data/SVStructures.java): discordant read-pair clusters by orientation
    // and side, plus their rolling right edges. DEL clusters feed findDELdisc; INV clusters (svfinv5/
    // svrinv5/svfinv3/svrinv3) feed findINV/findINVsub. DUP clusters are collected only for the exact
    // cross-orientation disc bookkeeping (findDUPdisc is not ported; no DUP output on this dataset).
    std::vector<Sclip> svfdel, svrdel;
    int  svdelfend = 0, svdelrend = 0;
    std::vector<Sclip> svfdup, svrdup;
    int  svdupfend = 0, svduprend = 0;
    std::vector<Sclip> svfinv5, svrinv5, svfinv3, svrinv3;
    int  svinvfend5 = 0, svinvrend5 = 0, svinvfend3 = 0, svinvrend3 = 0;
    // Inter-chromosomal (fusion/translocation) discordant-pair clusters, keyed by mate chromosome name
    // (CigarParser prepareSVStructuresForAnalysis inter-chr branch). No fusion variants are emitted, but
    // these clusters DO carry soft clips into SOFTP2SV, so findsv can skip a soft clip already claimed by
    // a translocation cluster (this is how Java suppresses the chr18:18518112 split-read <INV>).
    std::map<std::string, std::vector<Sclip>> svffus, svrfus;
    int sclipSeq = 0;   // creation counter for Sclip.insOrder
    std::vector<std::string> svffusOrder, svrfusOrder;   // first-insertion order of the keys (Java HashMap bucket order ties)
    std::map<std::string, int> svfusfend, svfusrend;
    std::map<int, SVInfo> svInfoAt;             // position -> SV marker (pairs/splits/clusters)
    // StructuralVariantsProcessor.SOFTP2SV: soft-clip position -> the SV clusters whose dominant soft
    // clip sits there, sorted by varsCount descending (VariationRealigner.filterSV populates it; the
    // pointers stay valid because the svf*/svr* vectors are not mutated after filterSVStructures). findsv
    // consults SOFTP2SV[p][0].used to skip a soft clip already claimed by a discordant SV cluster.
    std::map<int, std::vector<Sclip*>> SOFTP2SV;
    std::unordered_map<std::string,int> spliceCount; // -i: intron -> read count (CigarParser.spliceCount)
    std::vector<std::string> spliceOrder;       // -i: intron keys in first-insertion order
    std::set<std::string> splice;               // intron junctions "start-end" from N CIGAR ops
    int  maxReadLength = 0;
    int  chrLen = 0;            // length of the region's contig (for breakpoint bounds)
    long totalReads = 0;
    long dupReads = 0;
    double duprate() const { return totalReads > 0 ? (double)dupReads / (double)(totalReads + dupReads) : 0.0; }
};

// Reads the BAM over [region.start,region.end] (+halo) and accumulates per-position variation
// counts by walking each record's CIGAR. This is the memory-streaming heart of the port: records
// are consumed one at a time (htslib iterator), never held in a list. Ports CigarParser.java's
// per-base counting for M/=/X, I and D operations. Soft-clip consensus / realignment / SV are not
// yet implemented (documented in README) and so indel realignment adjustments are absent.
class CigarParser {
public:
    CigarParser(const Config& cfg, Reference& ref, BamReader& bam) : cfg_(cfg), ref_(ref), bam_(bam) {}

    // Fills `out` for the given region. Returns false on I/O error. When reloadMode is true, this is a
    // StructuralVariantsProcessor partialPipeline reload: reads are re-parsed to accumulate coverage /
    // variations / soft-clips at a far SV breakpoint into an existing `out`, and SV-cluster building is
    // skipped (Java's reload uses a throwaway SVStructures).
    bool process(const Region& region, VariationData& out, bool reloadMode = false);

    // -y: text printed as Scope.bam in the "TIME: Start/Finish parsing SAM" lines (default: the BAM path;
    // the combineAnalysis merged pipeline uses "bam1:bam2"); quiet() suppresses them for the second
    // parser of a merged pass (Java parses both BAMs in one CigarParser run).
    CigarParser& label(const std::string& l) { label_ = l; return *this; }
    CigarParser& quiet() { quiet_ = true; return *this; }

private:
    std::string label_;
    bool quiet_ = false;
    const Config& cfg_;
    Reference& ref_;
    BamReader& bam_;
};

} // namespace vardict
