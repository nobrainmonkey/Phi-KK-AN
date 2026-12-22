// Run via run_impulse.sh. The card generates uncut phi -> K+ K- pairs in |y| < 0.5.
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

void count_impulse(double totalMb, int expected)
{
    std::ifstream input("slight.out");
    int generated = 0, accepted = 0;
    std::string tag, line;
    while (input >> tag)
    {
        int event, tracks, vertices;
        if (tag != "EVENT:" || !(input >> event >> tracks >> vertices) || tracks != 2 || vertices != 1)
            throw std::runtime_error("Expected a STARlight two-track event");
        input >> tag;
        if (tag != "VERTEX:") throw std::runtime_error("Missing STARlight vertex");
        std::getline(input, line);
        double px = 0, py = 0;
        int pdg[2];
        for (int i = 0; i < 2; i++)
        {
            int code, id, track, vertex;
            double x, y, z;
            if (!(input >> tag >> code >> x >> y >> z >> id >> track >> vertex >> pdg[i]) || tag != "TRACK:" || id != event)
                throw std::runtime_error("Invalid STARlight track");
            px += x;
            py += y;
        }
        if (std::abs(pdg[0]) != 321 || pdg[0] != -pdg[1]) throw std::runtime_error("Expected K+ K-");
        generated++;
        if (std::hypot(px, py) <= 0.10) accepted++;
    }
    if (generated != expected || accepted == 0 || !(totalMb > 0))
        throw std::runtime_error("Incomplete STARlight sample or missing cross section");
    std::ofstream out("starlight_impulse.txt");
    out << "# total_mb  generated  pair_pt_le_0.10_GeV_c\n"
        << totalMb << "  " << generated << "  " << accepted << std::endl;
    if (!out) throw std::runtime_error("Cannot write STARlight counts");
    std::cout << "STARlight IA: " << accepted << "/" << generated << " pairs, "
              << totalMb * accepted / generated << " mb in the coherent window\n";
}
