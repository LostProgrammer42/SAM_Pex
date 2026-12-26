// Spef.cpp -- the RC network as a SPEF file (IEEE 1481) that timing tools read (OpenSTA, PrimeTime, Tempus).
// Included by Pex_Test.cpp (unity build) after RCNet.cpp.
//
//   * One *D_NET per netlist signal net.  Not written: supply nets (VDD / VSS / GND / VCC, and SUPPLY lines of the
//     pins file) and cell-local nets (LOCAL lines: a cell's internal wiring, an unconnected pin, LEF obstructions).
//     Their coupling to a written net becomes capacitance to ground at that net's node, as extractors do.
//   * Cell pins (*I instance:pin) and top-level ports (*P port) come from the pins file (--pins, written by
//     Gds_To_Def.py / Lef_To_Def.py): each is put on the node of its net that lies inside the pin's metal.
//   * Ground (substrate) capacitance of a net is spread over its nodes by wire length (half of each wire stretch's
//     share to each end).  Coupling capacitors are the network's own, listed in both nets' *CAP sections.
//   * Units: capacitance in pF, resistance in ohm (as OpenROAD writes them).
#pragma once

// A cell pin or top-level port, from the pins file.
struct PinSpot {
    bool isPort = false;
    string instance, pin, net, direction = "B", cell;   // a port: pin = the port name, instance empty
    vector<pair<int, Rect>> rects;                       // (layer index, metal of the pin), um
};

// Pins file, one line each:
//   PIN <instance> <pin> <net> <I|O|B> <cell> <layer> <x1> <y1> <x2> <y2>     (several lines: several rectangles)
//   PORT <port> <net> <I|O|B> <layer> <x1> <y1> <x2> <y2>
//   LOCAL <net>         a net that is not in the netlist (its capacitance goes to ground)
//   SUPPLY <net>        a power / ground net (same; added to VDD / VSS / GND / VCC)
inline bool readPinsFile(const string& path, const Tech& tech, vector<PinSpot>& pins, set<string>& localNets,
                         set<string>* supplyNets = nullptr) {
    ifstream file(path);
    if (!file) {
        fprintf(stderr, "error: cannot open pins file '%s'\n", path.c_str());
        return false;
    }
    map<string, int> indexOfPin;
    string line;
    int lineNo = 0, unknownLayers = 0;
    while (getline(file, line)) {
        ++lineNo;
        size_t hash = line.find('#');
        if (hash != string::npos) line = line.substr(0, hash);
        istringstream in(line);
        string keyword;
        if (!(in >> keyword)) continue;
        auto bad = [&](const char* expected) {
            fprintf(stderr, "error: %s:%d: expected %s\n", path.c_str(), lineNo, expected);
            return false;
        };
        if (keyword == "LOCAL" || keyword == "SUPPLY") {
            string net;
            if (!(in >> net)) return bad("LOCAL|SUPPLY <net>");
            localNets.insert(net);
            if (keyword == "SUPPLY" && supplyNets) supplyNets->insert(net);
            continue;
        }
        PinSpot spot;
        string layerName;
        Rect rect;
        if (keyword == "PIN") {
            if (!(in >> spot.instance >> spot.pin >> spot.net >> spot.direction >> spot.cell >> layerName >> rect.xMin >> rect.yMin >> rect.xMax >> rect.yMax))
                return bad("PIN <instance> <pin> <net> <I|O|B> <cell> <layer> <x1> <y1> <x2> <y2>");
        } else if (keyword == "PORT") {
            spot.isPort = true;
            if (!(in >> spot.pin >> spot.net >> spot.direction >> layerName >> rect.xMin >> rect.yMin >> rect.xMax >> rect.yMax))
                return bad("PORT <port> <net> <I|O|B> <layer> <x1> <y1> <x2> <y2>");
        } else {
            fprintf(stderr, "error: %s:%d: unknown keyword '%s'\n", path.c_str(), lineNo, keyword.c_str());
            return false;
        }
        if (spot.direction != "I" && spot.direction != "O" && spot.direction != "B") return bad("direction I, O or B");
        int layer = tech.layerIndex(layerName);
        if (layer < 0) { ++unknownLayers; continue; }
        string key = (spot.isPort ? "port " : "pin ") + spot.instance + ":" + spot.pin;
        auto found = indexOfPin.find(key);
        if (found == indexOfPin.end()) {
            indexOfPin[key] = (int)pins.size();
            spot.rects.push_back({layer, rect});
            pins.push_back(spot);
        } else {
            pins[found->second].rects.push_back({layer, rect});
        }
    }
    if (unknownLayers) fprintf(stderr, "warning: %s: %d pin rectangles on layers the tech file does not have, skipped\n", path.c_str(), unknownLayers);
    printf("Pins file %s: %zu pins / ports, %zu local or supply nets\n", path.c_str(), pins.size(), localNets.size());
    return true;
}

// Via pads lying entirely inside the metal of their own net on the same layer (contacts of a GDS layout, written
// as vias so that the layers are joined): they get no capacitance of their own.  The covering metal may be several
// rectangles (a polygon cut into slabs).  Returns how many pads were marked.
inline int markPadsInsideWires(Design& design, vector<QuadTree>& trees) {
    int marked = 0;
    for (Shape& pad : design.shapes) {
        if (!pad.isVia) continue;
        vector<Rect> cover;
        trees[pad.layer].query(pad.box, [&](int otherId) {
            const Shape& other = design.shapes[otherId];
            if (other.isVia || other.net != pad.net) return;
            Rect clipped{max(other.box.xMin, pad.box.xMin), max(other.box.yMin, pad.box.yMin),
                         min(other.box.xMax, pad.box.xMax), min(other.box.yMax, pad.box.yMax)};
            if (clipped.xMax > clipped.xMin && clipped.yMax > clipped.yMin) cover.push_back(clipped);
        });
        if (cover.empty()) continue;
        // area of the union of the covering pieces, on the grid of their own edges
        vector<double> xs, ys;
        for (const Rect& rect : cover) { xs.push_back(rect.xMin); xs.push_back(rect.xMax); ys.push_back(rect.yMin); ys.push_back(rect.yMax); }
        sort(xs.begin(), xs.end()); xs.erase(unique(xs.begin(), xs.end()), xs.end());
        sort(ys.begin(), ys.end()); ys.erase(unique(ys.begin(), ys.end()), ys.end());
        double covered = 0;
        for (size_t i = 0; i + 1 < xs.size(); ++i)
            for (size_t j = 0; j + 1 < ys.size(); ++j) {
                double midX = 0.5 * (xs[i] + xs[i + 1]), midY = 0.5 * (ys[j] + ys[j + 1]);
                for (const Rect& rect : cover)
                    if (midX > rect.xMin && midX < rect.xMax && midY > rect.yMin && midY < rect.yMax) {
                        covered += (xs[i + 1] - xs[i]) * (ys[j + 1] - ys[j]);
                        break;
                    }
            }
        double padArea = (pad.box.xMax - pad.box.xMin) * (pad.box.yMax - pad.box.yMin);
        if (covered >= padArea * (1 - 1e-9)) { pad.insideOwnWire = true; ++marked; }
    }
    return marked;
}

// A name as SPEF writes it: a character other than a letter, digit, _, the bus brackets [] and the divider / gets a
// backslash (e.g. clknet_0_counter.clk -> clknet_0_counter\.clk, as OpenRCX writes it).  Characters already escaped
// in the DEF name keep their one backslash.
inline string spefName(const string& name) {
    string out;
    for (size_t idx = 0; idx < name.size(); ++idx) {
        char c = name[idx];
        if (c == '\\' && idx + 1 < name.size()) { out += c; out += name[++idx]; continue; }
        if (!isalnum((unsigned char)c) && c != '_' && c != '[' && c != ']' && c != '/') out += '\\';
        out += c;
    }
    return out;
}

inline bool writeSpef(const string& path, const Design& design, const Tech& tech, const RCNetwork& network,
                      const vector<double>& groundPerNet, const vector<PinSpot>& pins, const set<string>& localNets) {
    const int netCount = (int)design.netNames.size();
    // which nets get a *D_NET
    vector<char> written(netCount, 0);
    for (int net = 0; net < netCount; ++net)
        written[net] = !design.netIsSupply[net] && !localNets.count(design.netNames[net]);

    // ---- pins and ports onto nodes ----
    vector<vector<int>> nodesOfNet(netCount);
    for (const RCNode& node : network.nodes) nodesOfNet[node.net].push_back(node.id);
    map<int, string> nodeLabel;                  // node -> its pin / port name (the first one put there)
    struct Alias { int node; string label; };     // a second pin on a node already named: an extra SPEF node
    vector<Alias> aliases;
    struct PinOut { const PinSpot* pin; int node; string label; double x, y; };
    vector<vector<PinOut>> pinsOfNet(netCount);
    int pinsMissingNet = 0, pinsNoNode = 0, pinsOfLocal = 0;
    for (const PinSpot& pin : pins) {
        auto netFound = design.netIdByName.find(pin.net);
        if (netFound == design.netIdByName.end()) { ++pinsMissingNet; continue; }
        int net = netFound->second;
        if (!written[net]) { ++pinsOfLocal; continue; }
        // the pin's biggest rectangle decides where the pin is
        const pair<int, Rect>* main = &pin.rects[0];
        for (const auto& rect : pin.rects)
            if ((rect.second.xMax - rect.second.xMin) * (rect.second.yMax - rect.second.yMin) >
                (main->second.xMax - main->second.xMin) * (main->second.yMax - main->second.yMin)) main = &rect;
        double centerX = 0.5 * (main->second.xMin + main->second.xMax), centerY = 0.5 * (main->second.yMin + main->second.yMax);
        auto nearestNode = [&](double grow, bool preferFree) {
            int best = -1;
            double bestDistance = 1e30;
            for (int nodeId : nodesOfNet[net]) {
                const RCNode& node = network.nodes[nodeId];
                bool onPin = false;
                for (const auto& rect : pin.rects)
                    onPin = onPin || (node.layer == rect.first && node.x >= rect.second.xMin - grow - GEOM_EPS && node.x <= rect.second.xMax + grow + GEOM_EPS &&
                                      node.y >= rect.second.yMin - grow - GEOM_EPS && node.y <= rect.second.yMax + grow + GEOM_EPS);
                if (!onPin || (preferFree && nodeLabel.count(nodeId))) continue;
                double distance = hypot(node.x - centerX, node.y - centerY);
                if (distance < bestDistance) { bestDistance = distance; best = nodeId; }
            }
            return best;
        };
        int node = nearestNode(0, true);
        if (node < 0) node = nearestNode(0, false);
        if (node < 0) node = nearestNode(1.0, true);
        if (node < 0) node = nearestNode(1.0, false);
        if (node < 0) { ++pinsNoNode; continue; }
        string label = pin.isPort ? spefName(pin.pin) : spefName(pin.instance) + ":" + spefName(pin.pin);
        if (!nodeLabel.count(node)) nodeLabel[node] = label;
        else aliases.push_back({node, label});
        pinsOfNet[net].push_back({&pin, node, label, network.nodes[node].x, network.nodes[node].y});   // *C: where the pin's node is
    }

    // ---- ground on the nodes: the net's ground spread by wire length, plus coupling to nets not written ----
    vector<double> groundOfNode(network.nodes.size(), 0.0);
    vector<double> lengthOfNet(netCount, 0.0);
    for (const Resistor& resistor : network.resistors)
        if (resistor.wireShapeId >= 0) lengthOfNet[network.nodes[resistor.nodeA].net] += resistor.length;
    if (tech.groundOn) {
        for (const Resistor& resistor : network.resistors) {
            int net = network.nodes[resistor.nodeA].net;
            if (resistor.wireShapeId < 0 || lengthOfNet[net] <= 0 || net >= (int)groundPerNet.size()) continue;
            double share = groundPerNet[net] * resistor.length / lengthOfNet[net];
            groundOfNode[resistor.nodeA] += share / 2;
            groundOfNode[resistor.nodeB] += share / 2;
        }
        for (int net = 0; net < netCount && net < (int)groundPerNet.size(); ++net)   // nets with no wire stretch: equal shares
            if (lengthOfNet[net] <= 0 && !nodesOfNet[net].empty())
                for (int nodeId : nodesOfNet[net]) groundOfNode[nodeId] += groundPerNet[net] / nodesOfNet[net].size();
    }
    double groundedCouplingFF = 0;
    for (const Capacitor& cap : network.capacitors) {
        int netA = network.nodes[cap.nodeA].net, netB = network.nodes[cap.nodeB].net;
        if (written[netA] && !written[netB]) { groundOfNode[cap.nodeA] += cap.capFF; groundedCouplingFF += cap.capFF; }
        if (written[netB] && !written[netA]) { groundOfNode[cap.nodeB] += cap.capFF; groundedCouplingFF += cap.capFF; }
    }

    // ---- names: nets as *<index> (NAME_MAP); nodes as *<index>:<k>, or the pin's name ----
    vector<int> mapIndex(netCount, 0);
    int mapped = 0;
    for (int net = 0; net < netCount; ++net)
        if (written[net]) mapIndex[net] = ++mapped;
    vector<int> nodeNumber(network.nodes.size(), 0);
    vector<int> nextNumber(netCount, 1);
    auto nodeName = [&](int nodeId) {
        auto labelled = nodeLabel.find(nodeId);
        if (labelled != nodeLabel.end()) return labelled->second;
        int net = network.nodes[nodeId].net;
        if (!nodeNumber[nodeId]) nodeNumber[nodeId] = nextNumber[net]++;
        return "*" + to_string(mapIndex[net]) + ":" + to_string(nodeNumber[nodeId]);
    };
    auto pf = [](double fF) {
        char buffer[32];
        snprintf(buffer, sizeof buffer, "%.6g", fF * 1e-3);
        return string(buffer);
    };

    FILE* out = fopen(path.c_str(), "w");
    if (!out) {
        fprintf(stderr, "error: cannot write '%s'\n", path.c_str());
        return false;
    }
    time_t now = time(nullptr);
    char date[64];
    strftime(date, sizeof date, "%a %b %d %H:%M:%S %Y", localtime(&now));
    fprintf(out, "*SPEF \"ieee 1481-1999\"\n*DESIGN \"%s\"\n*DATE \"%s\"\n*VENDOR \"SAMPEX\"\n*PROGRAM \"pex\"\n*VERSION \"1.0\"\n"
                 "*DESIGN_FLOW \"NAME_SCOPE LOCAL\" \"PIN_CAP NONE\"\n*DIVIDER /\n*DELIMITER :\n*BUS_DELIMITER []\n"
                 "*T_UNIT 1 NS\n*C_UNIT 1 PF\n*R_UNIT 1 OHM\n*L_UNIT 1 HENRY\n\n*NAME_MAP\n",
            design.name.empty() ? "design" : design.name.c_str(), date);
    for (int net = 0; net < netCount; ++net)
        if (written[net]) fprintf(out, "*%d %s\n", mapIndex[net], spefName(design.netNames[net]).c_str());
    bool anyPort = false;
    for (const PinSpot& pin : pins) anyPort = anyPort || pin.isPort;
    if (anyPort) {
        fprintf(out, "\n*PORTS\n");
        for (const PinSpot& pin : pins)
            if (pin.isPort) fprintf(out, "%s %s\n", spefName(pin.pin).c_str(), pin.direction.c_str());
    }

    // capacitors and resistors of each net (one pass, so that writing stays linear in the design's size)
    vector<vector<int>> capsOfNet(netCount), resistorsOfNet(netCount), aliasesOfNet(netCount);
    for (size_t idx = 0; idx < network.capacitors.size(); ++idx) {
        int netA = network.nodes[network.capacitors[idx].nodeA].net, netB = network.nodes[network.capacitors[idx].nodeB].net;
        if (!written[netA] || !written[netB]) continue;
        capsOfNet[netA].push_back((int)idx);
        if (netB != netA) capsOfNet[netB].push_back((int)idx);
    }
    for (size_t idx = 0; idx < network.resistors.size(); ++idx) resistorsOfNet[network.nodes[network.resistors[idx].nodeA].net].push_back((int)idx);
    for (size_t idx = 0; idx < aliases.size(); ++idx) aliasesOfNet[network.nodes[aliases[idx].node].net].push_back((int)idx);
    UnionFind joined((int)network.nodes.size());

    int netsWritten = 0, netsSplit = 0, zeroOhm = 0;
    for (int net = 0; net < netCount; ++net) {
        if (!written[net] || nodesOfNet[net].empty()) continue;
        ++netsWritten;
        // *CAP entries of this net, and its total
        vector<string> capLines;
        double totalFF = 0;
        for (int nodeId : nodesOfNet[net])
            if (groundOfNode[nodeId] > 0) { capLines.push_back(nodeName(nodeId) + " " + pf(groundOfNode[nodeId])); totalFF += groundOfNode[nodeId]; }
        map<pair<int, int>, double> couplingOfNodes;   // several capacitors between the same two nodes: one line
        for (int capIdx : capsOfNet[net]) {
            const Capacitor& cap = network.capacitors[capIdx];
            int netA = network.nodes[cap.nodeA].net;
            int mine = netA == net ? cap.nodeA : cap.nodeB, other = netA == net ? cap.nodeB : cap.nodeA;
            couplingOfNodes[{mine, other}] += cap.capFF;
            totalFF += cap.capFF;
        }
        for (const auto& entry : couplingOfNodes)
            capLines.push_back(nodeName(entry.first.first) + " " + nodeName(entry.first.second) + " " + pf(entry.second));
        // *RES entries, and whether the net's resistors join all its nodes
        vector<string> resLines;
        for (int resIdx : resistorsOfNet[net]) {
            const Resistor& resistor = network.resistors[resIdx];
            if (resistor.ohms <= 0) ++zeroOhm;
            char buffer[32];
            snprintf(buffer, sizeof buffer, "%.6g", resistor.ohms);
            resLines.push_back(nodeName(resistor.nodeA) + " " + nodeName(resistor.nodeB) + " " + buffer);
            joined.unite(resistor.nodeA, resistor.nodeB);
        }
        for (int aliasIdx : aliasesOfNet[net]) resLines.push_back(nodeName(aliases[aliasIdx].node) + " " + aliases[aliasIdx].label + " 0.001");
        set<int> parts;
        for (int nodeId : nodesOfNet[net]) parts.insert(joined.findRoot(nodeId));
        if (parts.size() > 1) ++netsSplit;

        fprintf(out, "\n*D_NET *%d %s\n*CONN\n", mapIndex[net], pf(totalFF).c_str());
        for (const PinOut& pinOut : pinsOfNet[net]) {
            if (pinOut.pin->isPort) fprintf(out, "*P %s %s *C %.4f %.4f\n", pinOut.label.c_str(), pinOut.pin->direction.c_str(), pinOut.x, pinOut.y);
            else fprintf(out, "*I %s %s *C %.4f %.4f *D %s\n", pinOut.label.c_str(), pinOut.pin->direction.c_str(), pinOut.x, pinOut.y, pinOut.pin->cell.c_str());
        }
        for (int nodeId : nodesOfNet[net])
            if (!nodeLabel.count(nodeId)) fprintf(out, "*N %s *C %.4f %.4f\n", nodeName(nodeId).c_str(), network.nodes[nodeId].x, network.nodes[nodeId].y);
        fprintf(out, "*CAP\n");
        for (size_t idx = 0; idx < capLines.size(); ++idx) fprintf(out, "%zu %s\n", idx + 1, capLines[idx].c_str());
        fprintf(out, "*RES\n");
        for (size_t idx = 0; idx < resLines.size(); ++idx) fprintf(out, "%zu %s\n", idx + 1, resLines[idx].c_str());
        fprintf(out, "*END\n");
    }
    fclose(out);
    int pinsPlaced = 0;
    for (const auto& list : pinsOfNet) pinsPlaced += (int)list.size();
    printf("SPEF %s: %d nets, %d pins / ports on nodes; %.4f fF of coupling to supply / cell-local nets written as ground\n",
           path.c_str(), netsWritten, pinsPlaced, groundedCouplingFF);
    if (pinsOfLocal) printf("  %d pins belong to supply / cell-local nets (not written)\n", pinsOfLocal);
    if (pinsMissingNet) fprintf(stderr, "warning: %d pins name a net with no metal in the DEF (skipped)\n", pinsMissingNet);
    if (pinsNoNode) fprintf(stderr, "warning: %d pins have no node of their net within 1 um of their metal (skipped)\n", pinsNoNode);
    if (!aliases.empty()) printf("  %zu pins share a node with another pin: joined to it by 0.001 ohm\n", aliases.size());
    if (netsSplit) fprintf(stderr, "warning: %d nets are in more than one unconnected part in the SPEF (missing vias or contacts?)\n", netsSplit);
    if (zeroOhm) fprintf(stderr, "warning: %d resistors of 0 ohm (layers without RSHEET)\n", zeroOhm);
    return true;
}