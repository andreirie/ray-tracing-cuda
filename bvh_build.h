#ifndef BVH_BUILD_H
#define BVH_BUILD_H

#include <vector>
#include <algorithm>
#include <numeric>
#include <random>
#include <cfloat>
#include "bvh.h"

// Descrição POD de uma esfera + material (pode ser copiada com cudaMemcpy).
// mat: 0 = lambertian, 1 = metal, 2 = dielectric
struct SphereInfo {
    float c[3];
    float r;
    int   mat;
    float albedo[3];  // lambertian / metal
    float fuzz;       // metal
    float ref_idx;    // dielectric
};

struct BVHScene {
    std::vector<BVHNode>    nodes;    // nó 0 = raiz
    std::vector<SphereInfo> spheres;  // JÁ reordenadas na ordem da BVH
};

// ---------------------------------------------------------------------------
// Cena do Roger Allen (488 esferas), gerada no host.
// ---------------------------------------------------------------------------
inline std::vector<SphereInfo> generate_scene(unsigned seed = 1984)
{
    std::mt19937 gen(seed);
    std::uniform_real_distribution<float> U(0.0f, 1.0f);
    auto rnd = [&]() { return U(gen); };

    std::vector<SphereInfo> S;

    auto make = [](float cx, float cy, float cz, float r, int mat,
                   float ar, float ag, float ab, float fuzz, float ri) {
        SphereInfo s;
        s.c[0] = cx; s.c[1] = cy; s.c[2] = cz;
        s.r = r; s.mat = mat;
        s.albedo[0] = ar; s.albedo[1] = ag; s.albedo[2] = ab;
        s.fuzz = fuzz; s.ref_idx = ri;
        return s;
    };

    // chão
    S.push_back(make(0, -1000.0f, -1, 1000.0f, 0, 0.5f, 0.5f, 0.5f, 0.0f, 0.0f));

    for (int a = -11; a < 11; a++) {
        for (int b = -11; b < 11; b++) {
            float choose_mat = rnd();
            float cx = a + rnd();
            float cz = b + rnd();
            if (choose_mat < 0.8f) {
                S.push_back(make(cx, 0.2f, cz, 0.2f, 0,
                                 rnd() * rnd(), rnd() * rnd(), rnd() * rnd(),
                                 0.0f, 0.0f));
            } else if (choose_mat < 0.95f) {
                S.push_back(make(cx, 0.2f, cz, 0.2f, 1,
                                 0.5f * (1.0f + rnd()), 0.5f * (1.0f + rnd()),
                                 0.5f * (1.0f + rnd()),
                                 0.5f * rnd(), 0.0f));
            } else {
                S.push_back(make(cx, 0.2f, cz, 0.2f, 2,
                                 0, 0, 0, 0.0f, 1.5f));
            }
        }
    }

    // três esferas grandes
    S.push_back(make( 0, 1, 0, 1.0f, 2, 0, 0, 0, 0.0f, 1.5f));
    S.push_back(make(-4, 1, 0, 1.0f, 0, 0.4f, 0.2f, 0.1f, 0.0f, 0.0f));
    S.push_back(make( 4, 1, 0, 1.0f, 1, 0.7f, 0.6f, 0.5f, 0.0f, 0.0f));

    return S;
}

// ---------------------------------------------------------------------------
// Build recursivo (top-down, mediana no maior eixo dos centroides).
// Layout em pré-ordem: filho esquerdo de um nó interno = índice + 1.
// ---------------------------------------------------------------------------
inline int bvh_build_rec(std::vector<BVHNode>& nodes, std::vector<int>& idx,
                         const std::vector<SphereInfo>& S, int start, int end)
{
    const int me = (int)nodes.size();
    nodes.emplace_back();

    float mn[3]  = { FLT_MAX,  FLT_MAX,  FLT_MAX};
    float mx[3]  = {-FLT_MAX, -FLT_MAX, -FLT_MAX};
    float cmn[3] = { FLT_MAX,  FLT_MAX,  FLT_MAX};
    float cmx[3] = {-FLT_MAX, -FLT_MAX, -FLT_MAX};

    for (int i = start; i < end; i++) {
        const SphereInfo& s = S[idx[i]];
        for (int a = 0; a < 3; a++) {
            mn[a]  = std::min(mn[a],  s.c[a] - s.r);
            mx[a]  = std::max(mx[a],  s.c[a] + s.r);
            cmn[a] = std::min(cmn[a], s.c[a]);
            cmx[a] = std::max(cmx[a], s.c[a]);
        }
    }
    for (int a = 0; a < 3; a++) {
        nodes[me].mn[a] = mn[a];
        nodes[me].mx[a] = mx[a];
    }

    const int n = end - start;
    if (n <= 2) {                      // folha
        nodes[me].offset = start;
        nodes[me].count  = n;
        return me;
    }

    int axis = 0;
    float ext[3] = { cmx[0] - cmn[0], cmx[1] - cmn[1], cmx[2] - cmn[2] };
    if (ext[1] > ext[axis]) axis = 1;
    if (ext[2] > ext[axis]) axis = 2;

    const int mid = (start + end) / 2;
    std::nth_element(idx.begin() + start, idx.begin() + mid, idx.begin() + end,
        [&](int a, int b) { return S[a].c[axis] < S[b].c[axis]; });

    bvh_build_rec(nodes, idx, S, start, mid);              // esquerdo = me + 1
    const int right = bvh_build_rec(nodes, idx, S, mid, end);

    // reatribui por índice (emplace_back pode realocar o vector)
    nodes[me].offset = right;
    nodes[me].count  = 0;
    return me;
}

// ---------------------------------------------------------------------------
// Gera a cena, constrói a BVH e devolve nós + esferas reordenadas.
// ---------------------------------------------------------------------------
inline BVHScene build_bvh_scene(unsigned seed = 1984)
{
    std::vector<SphereInfo> S = generate_scene(seed);
    const int N = (int)S.size();

    std::vector<int> idx(N);
    std::iota(idx.begin(), idx.end(), 0);

    BVHScene out;
    out.nodes.reserve(2 * N);
    bvh_build_rec(out.nodes, idx, S, 0, N);

    out.spheres.resize(N);
    for (int i = 0; i < N; i++)
        out.spheres[i] = S[idx[i]];   // folhas apontam para este array reordenado

    return out;
}

#endif
