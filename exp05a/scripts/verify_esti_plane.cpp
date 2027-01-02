// Standalone read-only verifier reproducing FAST-LIO2's exact float32
// colPivHouseholderQr esti_plane() on the logged 5-point neighborhoods.
// Usage: verify_esti_plane <first_lin_snapshots.bin> <per_frame_summary.csv> <out.json>
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#pragma pack(push, 1)
struct SnapHeader {
    int32_t magic;
    int32_t seq;
    uint64_t ns;
    double stamp;
    int32_t ints[12];  // n0, ext, ok, nf, it, cv, att, valid, dof, sp, branch, n
};
struct XYZ { float x, y, z; };
struct LinRow { int32_t index; XYZ query; XYZ near_xyz[5]; };
#pragma pack(pop)

static_assert(sizeof(SnapHeader) == 72, "SnapHeader must be 72 bytes");
static_assert(sizeof(XYZ) == 12, "XYZ must be 12 bytes");
static_assert(sizeof(LinRow) == 76, "LinRow must be 76 bytes");

struct Stats {
    int64_t frames = 0;
    int64_t rows = 0;
    int64_t esti_pass = 0;
    int64_t esti_fail = 0;
    int64_t rank_lt_3 = 0;
    int64_t near_sing_1e4 = 0;
    int64_t near_sing_1e3 = 0;
    int64_t normal_flip = 0;
    int64_t exact_zero_h = 0;
    int64_t h_within_1e5m = 0;
    int64_t h_within_1e6m = 0;
    double max_normal_l2 = 0.0;
    double max_normal_angle_deg = 0.0;
    double max_abs_h_mm = 0.0;
    double max_plane_residual_m = 0.0;
    int worst_seq = -1;
    int worst_idx = -1;
    std::vector<float> h_diffs_mm;
};

static void read_exact(std::ifstream &f, void *buf, size_t n) {
    if (n == 0) return;
    f.read(reinterpret_cast<char *>(buf), static_cast<std::streamsize>(n));
    if (!f) throw std::runtime_error("Unexpected EOF reading binary file");
}

static bool next_kind4(std::ifstream &fl, int32_t &seq_out, std::vector<LinRow> &rows_out) {
    while (true) {
        int32_t hdr[3];
        fl.read(reinterpret_cast<char *>(hdr), sizeof(hdr));
        if (fl.eof()) return false;
        if (!fl) throw std::runtime_error("Corrupt lineage header");
        int32_t kind = hdr[0], seq = hdr[1], n = hdr[2];
        if (kind == 1 || kind == 2 || kind == 3) {
            fl.seekg(static_cast<std::streamoff>(n) * 12, std::ios::cur);
            if (!fl) throw std::runtime_error("Failed seeking lineage candidate record");
        } else if (kind == 4) {
            seq_out = seq;
            rows_out.resize(n);
            read_exact(fl, rows_out.data(), static_cast<size_t>(n) * sizeof(LinRow));
            return true;
        } else {
            throw std::runtime_error("Invalid lineage kind: " + std::to_string(kind));
        }
    }
}

static std::set<int> load_probe_seqs(const std::string &csv_path) {
    // Expect plain 2-column file: one scan_seq per line
    std::ifstream f(csv_path);
    if (!f) throw std::runtime_error("Cannot open probe seqs file: " + csv_path);
    std::set<int> s;
    int v;
    while (f >> v) s.insert(v);
    if (s.size() != 240) {
        throw std::runtime_error("Expected 240 probe seqs, got " + std::to_string(s.size()));
    }
    return s;
}

static void update_stats(
    Stats &st, int seq, int idx, bool pass, bool rk_lt3, bool ns4, bool ns3,
    double n_l2, double n_ang_deg, bool flip, double abs_h_mm, double max_pr) {
    st.rows++;
    if (pass) st.esti_pass++; else st.esti_fail++;
    if (rk_lt3) st.rank_lt_3++;
    if (ns4) st.near_sing_1e4++;
    if (ns3) st.near_sing_1e3++;
    if (flip) st.normal_flip++;
    if (abs_h_mm == 0.0) st.exact_zero_h++;
    if (abs_h_mm <= 0.01) st.h_within_1e5m++;
    if (abs_h_mm <= 0.001) st.h_within_1e6m++;
    if (n_l2 > st.max_normal_l2) st.max_normal_l2 = n_l2;
    if (n_ang_deg > st.max_normal_angle_deg) st.max_normal_angle_deg = n_ang_deg;
    if (abs_h_mm > st.max_abs_h_mm) {
        st.max_abs_h_mm = abs_h_mm;
        st.worst_seq = seq;
        st.worst_idx = idx;
    }
    if (max_pr > st.max_plane_residual_m) st.max_plane_residual_m = max_pr;
    st.h_diffs_mm.push_back(static_cast<float>(abs_h_mm));
}

static void write_stats_json(std::ostream &os, const std::string &name, Stats &st, bool comma) {
    double p50 = 0.0, p99 = 0.0;
    if (!st.h_diffs_mm.empty()) {
        std::sort(st.h_diffs_mm.begin(), st.h_diffs_mm.end());
        size_t n = st.h_diffs_mm.size();
        p50 = st.h_diffs_mm[n / 2];
        p99 = st.h_diffs_mm[static_cast<size_t>(0.99 * (n - 1))];
    }
    os << "  \"" << name << "\": {\n"
       << "    \"frames\": " << st.frames << ",\n"
       << "    \"rows\": " << st.rows << ",\n"
       << "    \"esti_plane_pass\": " << st.esti_pass << ",\n"
       << "    \"esti_plane_fail\": " << st.esti_fail << ",\n"
       << "    \"qr_rank_lt_3\": " << st.rank_lt_3 << ",\n"
       << "    \"near_singular_ratio_lt_1e4\": " << st.near_sing_1e4 << ",\n"
       << "    \"near_singular_ratio_lt_1e3\": " << st.near_sing_1e3 << ",\n"
       << "    \"normal_flip_count\": " << st.normal_flip << ",\n"
       << "    \"exact_zero_h_diff_count\": " << st.exact_zero_h << ",\n"
       << "    \"h_diff_le_1e6m_count\": " << st.h_within_1e6m << ",\n"
       << "    \"h_diff_le_1e5m_count\": " << st.h_within_1e5m << ",\n"
       << std::setprecision(12)
       << "    \"max_normal_l2_diff\": " << st.max_normal_l2 << ",\n"
       << "    \"max_normal_angle_deg\": " << st.max_normal_angle_deg << ",\n"
       << "    \"p50_abs_h_diff_mm\": " << p50 << ",\n"
       << "    \"p99_abs_h_diff_mm\": " << p99 << ",\n"
       << "    \"max_abs_h_diff_mm\": " << st.max_abs_h_mm << ",\n"
       << "    \"max_plane_residual_m\": " << st.max_plane_residual_m << ",\n"
       << "    \"worst_h_diff_seq\": " << st.worst_seq << ",\n"
       << "    \"worst_h_diff_row_down_idx\": " << st.worst_idx << "\n"
       << "  }" << (comma ? "," : "") << "\n";
}

int main(int argc, char **argv) {
    if (argc != 4) {
        std::cerr << "Usage: verify_esti_plane <snap.bin> <probe_seqs.txt> <out.json>\n";
        return 2;
    }
    std::string snap_path = argv[1];
    std::string probe_path = argv[2];
    std::string out_path = argv[3];

    auto probe_seqs = load_probe_seqs(probe_path);

    std::ifstream fs(snap_path, std::ios::binary);
    std::ifstream fl(snap_path + ".lineage", std::ios::binary);
    if (!fs || !fl) throw std::runtime_error("Cannot open snapshot or lineage file");

    char magic_s[12], magic_l[8];
    read_exact(fs, magic_s, 12);
    read_exact(fl, magic_l, 8);
    if (std::string(magic_s, 12) != std::string("EXP04A01\x01\x00\x00\x00", 12))
        throw std::runtime_error("Bad snapshot magic");
    if (std::string(magic_l, 8) != std::string("EXP05A01", 8))
        throw std::runtime_error("Bad lineage magic");

    Stats st_all, st_probe, st_first5;
    std::vector<double> vbuf(102), h_arr;
    std::vector<double> H_arr;
    std::vector<int32_t> idx_arr;
    std::vector<LinRow> lrows;

    const Eigen::Matrix<float, 5, 1> b = Eigen::Matrix<float, 5, 1>::Constant(-1.0f);
    const double rad2deg = 180.0 / 3.14159265358979323846;

    int32_t lseq = -1;
    while (true) {
        SnapHeader sh;
        fs.read(reinterpret_cast<char *>(&sh), sizeof(sh));
        if (fs.eof()) break;
        if (!fs) throw std::runtime_error("Corrupt snapshot header");
        int n = sh.ints[11];
        read_exact(fs, vbuf.data(), 102 * sizeof(double));
        H_arr.resize(static_cast<size_t>(n) * 12);
        h_arr.resize(n);
        idx_arr.resize(n);
        read_exact(fs, H_arr.data(), static_cast<size_t>(n) * 96);
        read_exact(fs, h_arr.data(), static_cast<size_t>(n) * 8);
        read_exact(fs, idx_arr.data(), static_cast<size_t>(n) * 4);

        if (!next_kind4(fl, lseq, lrows)) throw std::runtime_error("Missing lineage kind=4");
        if (lseq != sh.seq || static_cast<int>(lrows.size()) != n)
            throw std::runtime_error("Mismatch seq or n at seq=" + std::to_string(sh.seq));

        bool is_probe = probe_seqs.count(sh.seq) > 0;
        bool is_first5 = (sh.seq >= 3 && sh.seq <= 7);
        st_all.frames++;
        if (is_probe) st_probe.frames++;
        if (is_first5) st_first5.frames++;

        for (int i = 0; i < n; ++i) {
            const LinRow &lr = lrows[i];
            if (lr.index != idx_arr[i])
                throw std::runtime_error("row_down_idx mismatch at seq=" + std::to_string(sh.seq));

            Eigen::Matrix<float, 5, 3> A;
            for (int j = 0; j < 5; ++j) {
                A(j, 0) = lr.near_xyz[j].x;
                A(j, 1) = lr.near_xyz[j].y;
                A(j, 2) = lr.near_xyz[j].z;
            }
            auto qr = A.colPivHouseholderQr();
            Eigen::Matrix<float, 3, 1> nv = qr.solve(b);
            float nrm = nv.norm();
            float p0 = nv(0) / nrm, p1 = nv(1) / nrm, p2 = nv(2) / nrm, p3 = 1.0f / nrm;
            bool pass = true;
            double max_pr = 0.0;
            for (int j = 0; j < 5; ++j) {
                float rj = std::fabs(p0 * lr.near_xyz[j].x + p1 * lr.near_xyz[j].y + p2 * lr.near_xyz[j].z + p3);
                if (rj > max_pr) max_pr = rj;
                if (rj > 0.1f) pass = false;
            }
            float pd2 = p0 * lr.query.x + p1 * lr.query.y + p2 * lr.query.z + p3;
            float h_re = -pd2;

            const auto &mQR = qr.matrixQR();
            float r00 = std::fabs(mQR(0, 0));
            float r22 = std::fabs(mQR(2, 2));
            float r_ratio = r22 / std::max(r00, 1e-30f);
            bool rk_lt3 = (qr.rank() < 3);
            bool ns4 = (r_ratio < 1e-4f);
            bool ns3 = (r_ratio < 1e-3f);

            double nx = H_arr[static_cast<size_t>(i) * 12 + 0];
            double ny = H_arr[static_cast<size_t>(i) * 12 + 1];
            double nz = H_arr[static_cast<size_t>(i) * 12 + 2];
            double dx = static_cast<double>(p0) - nx;
            double dy = static_cast<double>(p1) - ny;
            double dz = static_cast<double>(p2) - nz;
            double n_l2 = std::sqrt(dx * dx + dy * dy + dz * dz);
            double dot = static_cast<double>(p0) * nx + static_cast<double>(p1) * ny + static_cast<double>(p2) * nz;
            double ref_n = std::sqrt(nx * nx + ny * ny + nz * nz);
            double rec_n = std::sqrt(double(p0) * p0 + double(p1) * p1 + double(p2) * p2);
            double cos_a = std::max(-1.0, std::min(1.0, dot / std::max(ref_n * rec_n, 1e-30)));
            double ang_deg = std::acos(cos_a) * rad2deg;
            bool flip = (dot < 0.0);
            double abs_h_mm = std::fabs(static_cast<double>(h_re) - h_arr[i]) * 1000.0;

            update_stats(st_all, sh.seq, lr.index, pass, rk_lt3, ns4, ns3, n_l2, ang_deg, flip, abs_h_mm, max_pr);
            if (is_probe)
                update_stats(st_probe, sh.seq, lr.index, pass, rk_lt3, ns4, ns3, n_l2, ang_deg, flip, abs_h_mm, max_pr);
            if (is_first5)
                update_stats(st_first5, sh.seq, lr.index, pass, rk_lt3, ns4, ns3, n_l2, ang_deg, flip, abs_h_mm, max_pr);
        }
    }

    std::ofstream fo(out_path);
    fo << "{\n"
       << "  \"method\": \"Exact float32 Eigen colPivHouseholderQr().solve(-1) matching FAST_LIO/include/common_lib.h esti_plane() with threshold=0.1f and original 5-point order\",\n";
    write_stats_json(fo, "all_3120_frames", st_all, true);
    write_stats_json(fo, "probe_240_frames", st_probe, true);
    write_stats_json(fo, "first5_post_init_frames_seq_3_7", st_first5, false);
    fo << "}\n";

    std::cout << "ESTI_PLANE_VERIFY_OK all_frames=" << st_all.frames
              << " all_rows=" << st_all.rows
              << " fail=" << st_all.esti_fail
              << " rank_lt3=" << st_all.rank_lt_3
              << " ns1e4=" << st_all.near_sing_1e4
              << " flip=" << st_all.normal_flip
              << " exact0=" << st_all.exact_zero_h
              << " max_h_mm=" << std::setprecision(9) << st_all.max_abs_h_mm
              << " max_ang_deg=" << st_all.max_normal_angle_deg
              << "\n";
    return 0;
}
