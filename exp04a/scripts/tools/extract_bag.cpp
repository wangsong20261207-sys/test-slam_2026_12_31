#include <rosbag/bag.h>
#include <rosbag/view.h>
#include <sensor_msgs/Imu.h>
#include <sensor_msgs/PointCloud2.h>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "Usage: " << argv[0] << " <in.bag> <out.bag>\n";
        return 2;
    }
    const std::string in_path = argv[1];
    const std::string out_path = argv[2];
    const std::vector<std::string> topics = {
        "/alphasense_driver_ros/imu",
        "/hesai/pandar"
    };

    auto t0 = std::chrono::steady_clock::now();
    rosbag::Bag in_bag, out_bag;
    in_bag.open(in_path, rosbag::bagmode::Read);
    out_bag.open(out_path, rosbag::bagmode::Write);
    out_bag.setCompression(rosbag::compression::LZ4);

    rosbag::View view(in_bag, rosbag::TopicQuery(topics));
    uint64_t n_imu = 0, n_lidar = 0;
    double imu_first_hdr = -1.0, imu_last_hdr = -1.0;
    double lid_first_hdr = -1.0, lid_last_hdr = -1.0;
    double imu_first_recv = -1.0, imu_last_recv = -1.0;
    double lid_first_recv = -1.0, lid_last_recv = -1.0;

    for (const rosbag::MessageInstance& m : view) {
        const std::string& topic = m.getTopic();
        const ros::Time& recv_t = m.getTime();
        if (topic == "/alphasense_driver_ros/imu") {
            auto msg = m.instantiate<sensor_msgs::Imu>();
            if (!msg) {
                std::cerr << "ERROR: failed to instantiate Imu message\n";
                return 3;
            }
            double h = msg->header.stamp.toSec();
            double r = recv_t.toSec();
            if (n_imu == 0) { imu_first_hdr = h; imu_first_recv = r; }
            imu_last_hdr = h; imu_last_recv = r;
            out_bag.write(topic, recv_t, *msg);
            ++n_imu;
        } else if (topic == "/hesai/pandar") {
            auto msg = m.instantiate<sensor_msgs::PointCloud2>();
            if (!msg) {
                std::cerr << "ERROR: failed to instantiate PointCloud2 message\n";
                return 4;
            }
            double h = msg->header.stamp.toSec();
            double r = recv_t.toSec();
            if (n_lidar == 0) { lid_first_hdr = h; lid_first_recv = r; }
            lid_last_hdr = h; lid_last_recv = r;
            out_bag.write(topic, recv_t, *msg);
            ++n_lidar;
            if (n_lidar % 500 == 0) {
                auto tn = std::chrono::steady_clock::now();
                double dt = std::chrono::duration<double>(tn - t0).count();
                std::cout << "[extract] lidar=" << n_lidar << " imu=" << n_imu
                          << " elapsed_s=" << std::fixed << std::setprecision(1) << dt << std::endl;
            }
        }
    }
    out_bag.close();
    in_bag.close();
    auto t1 = std::chrono::steady_clock::now();
    double dt = std::chrono::duration<double>(t1 - t0).count();

    std::cout << std::setprecision(17);
    std::cout << "DONE elapsed_s=" << dt << "\n"
              << "n_imu=" << n_imu
              << " imu_first_hdr=" << imu_first_hdr
              << " imu_last_hdr=" << imu_last_hdr
              << " imu_first_recv=" << imu_first_recv
              << " imu_last_recv=" << imu_last_recv << "\n"
              << "n_lidar=" << n_lidar
              << " lid_first_hdr=" << lid_first_hdr
              << " lid_last_hdr=" << lid_last_hdr
              << " lid_first_recv=" << lid_first_recv
              << " lid_last_recv=" << lid_last_recv << "\n";
    return 0;
}
