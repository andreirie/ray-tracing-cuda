#ifndef BVH_H
#define BVH_H

#include <cfloat>
#include "vec3.h"
#include "ray.h"
#include "hitable.h"

// Nó da BVH em array plano (32 bytes).
//  - count > 0  : folha. Primitivas em [offset, offset + count) do array reordenado.
//  - count == 0 : nó interno. Filho esquerdo = índice do nó + 1; filho direito = offset.
struct BVHNode {
    float mn[3];
    int   offset;
    float mx[3];
    int   count;
};

// Teste raio-AABB pelo método dos slabs.
// inv = 1 / direção do raio (calculado uma vez por raio).
__device__ inline bool hit_aabb(const BVHNode& n, const vec3& o, const vec3& inv,
                                float tmin, float tmax)
{
    for (int a = 0; a < 3; a++) {
        float t0 = (n.mn[a] - o[a]) * inv[a];
        float t1 = (n.mx[a] - o[a]) * inv[a];
        if (inv[a] < 0.0f) {
            float t = t0; t0 = t1; t1 = t;
        }
        tmin = fmaxf(tmin, t0);
        tmax = fminf(tmax, t1);
        if (tmax <= tmin) return false;
    }
    return true;
}

// Travessia iterativa com pilha local.
//  nodes : array de BVHNode no device
//  list  : array de hitable* no device, NA ORDEM reordenada pela BVH
__device__ inline bool hit_bvh(const BVHNode* nodes, hitable** list,
                               const ray& r, float t_min, float t_max,
                               hit_record& rec)
{
    const vec3 o = r.origin();
    const vec3 d = r.direction();
    const vec3 inv(1.0f / d.x(), 1.0f / d.y(), 1.0f / d.z());

    int stack[64];
    int sp = 0;
    stack[sp++] = 0;

    bool  hit_any = false;
    float closest = t_max;
    hit_record tmp;

    while (sp > 0) {
        const int i = stack[--sp];
        const BVHNode& n = nodes[i];

        if (!hit_aabb(n, o, inv, t_min, closest))
            continue;

        if (n.count > 0) {
            // folha
            for (int k = 0; k < n.count; k++) {
                if (list[n.offset + k]->hit(r, t_min, closest, tmp)) {
                    hit_any = true;
                    closest = tmp.t;
                    rec = tmp;
                }
            }
        } else {
            // interno: empilha direito, depois esquerdo (esquerdo sai primeiro)
            stack[sp++] = n.offset;
            stack[sp++] = i + 1;
        }
    }
    return hit_any;
}

#endif
