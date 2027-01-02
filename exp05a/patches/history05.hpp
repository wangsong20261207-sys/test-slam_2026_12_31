// Offline tracing only. Do not change any point, k-d tree, filter state or selection.
#include <stdexcept>
#include <vector>
#include <fstream>
#include <cstdint>
namespace exp05 {
static_assert(sizeof(float)==4 && sizeof(int32_t)==4 && NUM_MATCH_POINTS==5, "exp05 requires the locked build");
static std::ofstream sink;
static bool pending=false;
struct XYZ {float x,y,z;};
struct Row {int32_t index; XYZ query; XYZ near_xyz[5];};
static_assert(sizeof(Row)==76 && sizeof(XYZ)==12, "unexpected record size");
template<class P> XYZ copy_xyz(const P &p) {return {p.x,p.y,p.z};}
void open_trace(const std::string &path) {
    sink.exceptions(std::ios::badbit|std::ios::failbit);
    sink.open(path+".lineage",std::ios::out|std::ios::trunc|std::ios::binary);
    sink.write("EXP05A01",8);
}
template<class T> void write_frame(int kind,int seq,const std::vector<T> &items) {
    const int32_t h[3]={kind,seq,static_cast<int32_t>(items.size())};
    sink.write(reinterpret_cast<const char*>(h),sizeof h);
    if (!items.empty()) sink.write(reinterpret_cast<const char*>(items.data()),items.size()*sizeof(T));
}
template<class Points> void offered(int kind,int seq,const Points &p) {
    if (!sink.is_open()) return;
    std::vector<XYZ> v; v.reserve(p.size());
    for (const auto &pt:p) v.push_back(copy_xyz(pt));
    write_frame(kind,seq,v);
}
template<class Index,class Points,class Neighbors>
void capture(int seq,const Index &ids,const Points &p,const Neighbors &nearest) {
    if (!pending) return;
    pending=false;
    std::vector<Row> v; v.reserve(ids.size());
    for (const auto i:ids) {
        Row r; r.index=i; r.query=copy_xyz(p.at(i));
        const auto &nn=nearest.at(i);
        if (nn.size()!=5) throw std::runtime_error("exp05 requires exactly five neighbors");
        for (int j=0;j<5;++j) r.near_xyz[j]=copy_xyz(nn[j]);
        v.push_back(r);
    }
    write_frame(4,seq,v);
}
} // namespace exp05
