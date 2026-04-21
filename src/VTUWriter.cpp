#include "VTUWriter.h"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>

namespace {
// форматирование номера кадра с ведущими нулями
std::string zeroPad(int value, int width = 5) {
    std::ostringstream ss;
    ss << std::setw(width) << std::setfill('0') << value;
    return ss.str();
}
}

namespace VTUWriter {

// запись одного кадра в vtu только для активных частиц
void writeFrame(const std::string& output_dir,
                int frame_id,
                const std::vector<Particle>& particles,
                double center_z,
                double total_heat_power) {
    namespace fs = std::filesystem;
    fs::create_directories(output_dir);

    const std::string filename = (fs::path(output_dir) / ("frame_" + zeroPad(frame_id) + ".vtu")).string();
    std::ofstream out(filename);
    if (!out) return;

    // собираем индексы частиц, которые еще участвуют в расчете
    std::vector<int> alive;
    alive.reserve(particles.size());
    for (int i = 0; i < static_cast<int>(particles.size()); ++i) {
        if (particles[i].active) alive.push_back(i);
    }

    const int n = static_cast<int>(alive.size());

    out << "<?xml version=\"1.0\"?>\n";
    out << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
    out << "<UnstructuredGrid>\n";
    out << "<Piece NumberOfPoints=\"" << n << "\" NumberOfCells=\"" << n << "\">\n";

    // геометрия частиц как набор точек
    out << "<Points>\n";
    out << "<DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for (int idx : alive) {
        const auto& p = particles[idx];
        out << p.pos.x << ' ' << p.pos.y << ' ' << p.pos.z << '\n';
    }
    out << "</DataArray>\n";
    out << "</Points>\n";

    // каждая частица записывается как отдельная vtk_vertex-ячейка
    out << "<Cells>\n";
    out << "<DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n";
    for (int i = 0; i < n; ++i) out << i << '\n';
    out << "</DataArray>\n";
    out << "<DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n";
    for (int i = 1; i <= n; ++i) out << i << '\n';
    out << "</DataArray>\n";
    out << "<DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n";
    for (int i = 0; i < n; ++i) out << 1 << '\n';
    out << "</DataArray>\n";
    out << "</Cells>\n";

    // вспомогательные записи скалярных полей в pointdata
    auto scalar = [&](const char* name, auto getter) {
        out << "<DataArray type=\"Float64\" Name=\"" << name << "\" format=\"ascii\">\n";
        for (int idx : alive) out << getter(particles[idx]) << '\n';
        out << "</DataArray>\n";
    };

    auto scalar_u8 = [&](const char* name, auto getter) {
        out << "<DataArray type=\"UInt8\" Name=\"" << name << "\" format=\"ascii\">\n";
        for (int idx : alive) out << static_cast<int>(getter(particles[idx])) << '\n';
        out << "</DataArray>\n";
    };

    // поля частиц для визуализации в paraview
    out << "<PointData>\n";
    scalar("rho", [](const Particle& p) { return p.rho; });
    scalar("pressure", [](const Particle& p) { return p.pressure; });
    scalar("temperature", [](const Particle& p) { return p.temperature; });
    scalar("enthalpy", [](const Particle& p) { return p.enthalpy; });
    scalar("liquid_fraction", [](const Particle& p) { return p.liquid_fraction; });
    scalar("nu", [](const Particle& p) { return p.nu; });
    scalar("center_z", [center_z](const Particle&) { return center_z; });
    scalar("total_heat_power", [total_heat_power](const Particle&) { return total_heat_power; });
    scalar_u8("surface", [](const Particle& p) { return p.surface; });
    scalar_u8("detached", [](const Particle& p) { return p.detached; });

    out << "<DataArray type=\"Float64\" Name=\"velocity\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for (int idx : alive) {
        const auto& p = particles[idx];
        out << p.vel.x << ' ' << p.vel.y << ' ' << p.vel.z << '\n';
    }
    out << "</DataArray>\n";

    out << "</PointData>\n";
    out << "</Piece>\n";
    out << "</UnstructuredGrid>\n";
    out << "</VTKFile>\n";
}
}
