// Pair_Types.cpp -- the types shared by the extractor (Pex_Test.cpp), the line ends (Ends.cpp), the inter-layer
// table (Interlayer.cpp) and the RC network (RCNet.cpp): the coupling of a pair, its geometry, and the shape finder.
// Included by Pex_Test.cpp (unity build) right after Helpers.cpp.
#pragma once
#include <functional>
#include <map>

// Finds shapes on `layer` whose box overlaps `region` and calls visit(id) for each (duplicates are harmless).
// The tree extractor answers this with a quad tree query, the brute-force check with a linear scan.
using ShapeFinder = function<void(int layer, const Rect& region, const function<void(int)>& visit)>;

struct Coupling {
    double sidewallFF = 0;     // same-layer sidewall coupling, fF
    double overlapFF = 0;  // adjacent-layer overlap coupling, fF
    double totalFF() const { return sidewallFF + overlapFF; }
};

// The dielectric slab between the two facing surfaces of one contributing pair (microns).
// Exported so the 3D visualizer can show exactly which walls a capacitance is measured across.
// One piece of a sidewall run, as handed to the RC network: [lo, hi] along the run and the capacitance on it.
// CAP_ENV OFF: the pieces are the clear (unblocked) intervals and C is spread evenly over them (today's model).
// CAP_ENV ON : every blocker piece (constant set of blockers), blocked or not, with C from the v1 captable; the
//              density / blocker values are kept for the output (densityBelow / densityAbove are length-weighted means of the
//              piece's density windows, span = blocker span across the gap, 0 = clear).
struct SidewallPiece {
    double runStart = 0, runEnd = 0, capFF = 0;
    double densityBelow = 0, densityAbove = 0, blockerWidth = 0;
};

struct PairGeometry {
    double slabXMin = 0, slabYMin = 0, slabZMin = 0, slabXMax = 0, slabYMax = 0, slabZMax = 0;  // slab box (x1<=x2 ...)
    double gap = 0;     // sidewall: edge-to-edge spacing; overlap: vertical dielectric gap
    double runLengthOrArea = 0;  // sidewall: parallel run length;  overlap: overlap area (um^2)
    char facingAxis = 'z';    // direction across which the two walls face each other: 'x', 'y' or 'z'
    double widthA = 0, widthB = 0;  // sidewall: the two wires' extents across the gap (their widths; width captables)
    double clearRunLength = 0;  // sidewall: parallel run left after slab blocking (== extent if nothing blocks)
    vector<pair<double, double>> clearIntervals;  // sidewall: the unblocked sub-intervals [lo,hi] along the run (sum = clearRunLength)
    vector<SidewallPiece> pieces;             // sidewall: what the RC network places caps on (see SidewallPiece)
    char interlayerKind = 0;   // inter-layer table: 'X' crossing, 'P' parallel run, 0 otherwise (old formula / same layer)
};

struct ShapePair {
    int shapeA = -1, shapeB = -1;  // segment ids
    Coupling beforeBlocking;        // before slab blocking (every facing pair counted)
    Coupling coupling;          // after slab blocking (what is actually accumulated)
    PairGeometry geom;
    vector<int> blockerIds;  // shapes sitting inside the slab
    bool isDuplicate = false;      // INTERLAYER_DEDUP: a duplicate crossing at the same spot (c.overlap set to 0)
};

using NetPair = pair<int, int>;               // (lower net id, higher net id)
using CouplingMap = map<NetPair, Coupling>;   // the extracted coupling per net pair