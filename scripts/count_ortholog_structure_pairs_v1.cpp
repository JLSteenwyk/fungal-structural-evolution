// Use the verified reciprocal record reader shared with the original overlap audit.
#include "reciprocal_stream.hpp"
#include <cstdint>
#include <fstream>
using U = std::uint32_t;
using Count = std::uint64_t;
struct Protein { U species, family[2], models, single, stable, atlas, gene; };
static_assert(sizeof(Protein)==32, "Index layout");
struct Counts {
    Count total=0, shared=0, modeled=0, af=0, esm=0, same_seq=0,
          single=0, single_modeled=0, single_af=0, single_esm=0, single_same_seq=0;
    void add(const Protein &a, const Protein &b, bool same, bool both, bool unique) {
        ++total;
        if (!both) return;
        ++shared;
        const bool any=a.models && b.models;
        const bool alpha=(a.models & b.models & 1);
        const bool esmfold=(a.models & b.models & 2);
        modeled+=any; af+=alpha; esm+=esmfold; same_seq+=any && same;
        if (unique) {
            ++single;
            single_modeled+=any; single_af+=alpha; single_esm+=esmfold; single_same_seq+=any && same;
        }
    }
};
static_assert(sizeof(Counts)==11*sizeof(Count), "Count layout");
U decode(const char *p) {
    U value=0;
    for(int j=0; j<6; ++j)
        value=(value<<4) | (p[j]<='9' ? p[j]-'0' : p[j]-'a'+10);
    return value;
}
template<class T> void save(const std::string &path, const std::vector<T>& v) {
    std::ofstream file(path, std::ios::binary);
    file.write(reinterpret_cast<const char*>(v.data()), sizeof(T)*v.size());
    file.close();
    if(!file) throw std::runtime_error("Could not write "+path);
}
template<class T> void load(const char *path, std::vector<T>& v) {
    std::ifstream file(path, std::ios::binary);
    file.read(reinterpret_cast<char*>(v.data()), sizeof(T)*v.size());
    if(!file || file.peek()!=EOF) throw std::runtime_error("Invalid input size");
}
int main(int argc, char** argv) {
    try {
        if(argc!=9) throw std::runtime_error("Expected index, sequence groups, two streams, N, two family counts, output prefix");
        const U n=std::stoul(argv[5]);
        std::vector<Protein> genes(n);
        std::vector<U> seq(n), degree(n);
        load(argv[1], genes); load(argv[2], seq);
        std::vector<Counts> tables[2];
        for(int i=0;i<2;++i) tables[i].resize(std::stoul(argv[6+i]));
        Stream left(argv[3]), right(argv[4]);
        Key x,y;
        bool l=left.next(x), r=right.next(y);
        Count shared=0;
        while(l||r) {
            const bool use_left=l && (!r || x<=y);
            const bool use_right=r && (!l || y<=x);
            const bool both=use_left && use_right;
            auto &key=use_left ? x : y;
            U i=decode(key.data()), j=decode(key.data()+6);
            if(i>=j || j>=n) throw std::runtime_error("Invalid protein ordinal");
            auto &a=genes[i], &b=genes[j];
            if(a.species==b.species) throw std::runtime_error("Within-taxon ortholog pair");
            bool unique=both && a.single && b.single;
            for(int t=0;t<2;++t) {
                if(!(t==0 ? use_left : use_right)) continue;
                if(a.family[t]!=b.family[t]) throw std::runtime_error("Cross-family ortholog pair");
                tables[t].at(a.family[t]).add(a,b,seq[i]==seq[j],both,unique);
            }
            if(unique) { ++degree[i]; ++degree[j]; }
            if(both && ++shared%100000000==0) std::cerr<<shared<<" shared pairs"<<std::endl;
            if(use_left) l=left.next(x);
            if(use_right) r=right.next(y);
        }
        std::string prefix=argv[8];
        save(prefix+"profile.u64",tables[0]);
        save(prefix+"mafft.u64",tables[1]);
        save(prefix+"degree.u32",degree);
        std::cout<<left.count<<" "<<right.count<<" "<<shared<<"\n";
        return 0;
    } catch(const std::exception &e) { std::cerr<<e.what()<<"\n"; return 1; }
}
