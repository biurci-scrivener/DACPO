#pragma once
// Mesh trimming, shared by DACPO (through IPSR.h) and the standalone dacpo_psr tool.
//
// dacpo_psr is built without PCL, Open3D or OpenMP, so keep this header free of them: it may
// only use the standard library, 3dparty/kdtree.h and PoissonRecon's Point/Normal. The includer
// must already have pulled in PoissonRecon.h or PointStream.h for those two types.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <queue>
#include <unordered_map>
#include <utility>
#include <vector>
#include "kdtree.h"

// Same definitions as PoissionEntrance.h, which dacpo_psr does not include.
#ifndef MESH
#define MESH std::pair<std::vector<Point<REAL, DIM>>,std::vector<std::vector<int>>>
#endif
#ifndef POINTS_NORMALS
#define POINTS_NORMALS std::vector<std::pair<Point<REAL, DIM>, Normal<REAL, (int)DIM>>>
#endif

// Same as distance() in tools.h, which is too heavy to include here.
template<typename REAL, unsigned int DIM>
REAL _trim_distance(const Point<REAL, DIM>& p1, const Point<REAL, DIM>& p2) {
    REAL sum = 0;
    for (unsigned int i = 0; i < DIM; i++) {
        sum += (p1[i] - p2[i]) * (p1[i] - p2[i]);
    }
    return sqrt(sum);
}

template<typename REAL, unsigned int DIM>
void _select_tri(const MESH& mesh, const POINTS_NORMALS& op,
                std::vector<REAL>& pmdist,std::vector<int>& if_select,
                int k = 20)
{
    if (mesh.first.size() == 0) {
        printf("select_mesh::WARNING mesh.first.size()==%d, op.size()==%d", mesh.first.size(), op.size());
        return;
    }
    if_select = std::vector<int>(mesh.second.size(), 0);
    // 由三角面片中心构建kdtree
    std::vector<Point<REAL, DIM>> center_points(mesh.second.size(), Point<REAL, DIM>({0,0,0}));
    std::vector<kdt::KDTreePoint> vertices(mesh.second.size(), kdt::KDTreePoint({0,0,0}));
    kdt::KDTree<kdt::KDTreePoint> kdtree;
    for (int i = 0; i < mesh.second.size(); ++i)
    {
        auto v = (mesh.first[mesh.second[i][0]] + mesh.first[mesh.second[i][1]] + mesh.first[mesh.second[i][2]]) / 3;
        center_points[i] = v;
        std::array<REAL, 3> _p_{v[0], v[1], v[2]};
        vertices[i] = (kdt::KDTreePoint(_p_));
    }
    kdtree.build(vertices);
    pmdist.resize(op.size());
    // 遍历op中的点，找到距离op中的点最近的k个三角面片，设置if_select
    for(int i=0;i<op.size();i++){
        Point<REAL, DIM> p = op[i].first;
        auto idxs = kdtree.knnSearch(kdt::KDTreePoint({p[0], p[1], p[2]}), k);
        pmdist[i] = _trim_distance(p, center_points[idxs[0]]);
        for(int j=0;j<idxs.size();j++){
            if_select[idxs[j]] = 1;
        }
    }
}


/**
 * @brief 
 * 从mesh中提取距离op近的三角面片
 * @param mesh 原始点云 不作改变 
 * @param op 参考点云
 * @param pm_dist 返回op中的点到mesh中的点的平均距离 
 * @param k knn的k值
 * @return 提取后的MESH 
 */
template<typename REAL, unsigned int DIM>
MESH clean_mesh(const MESH& mesh, const POINTS_NORMALS& op,std::vector<REAL>& pmdist,int k = 20){
    if (mesh.first.size() == 0) {
        printf("clean_mesh::WARNING mesh.first.size()==%d, op.size()==%d", mesh.first.size(), op.size());
        return mesh;
    }
    std::vector<int> if_select(mesh.second.size(), 0);
    _select_tri(mesh,op,pmdist,if_select,k);    

    // 直接删除距离远的面片
    MESH cleaned_mesh;
    cleaned_mesh.first = std::vector<Point<REAL, DIM>>(mesh.first);
    for(int i=0;i<mesh.second.size();i++){
        if(if_select[i] == 1){
            cleaned_mesh.second.push_back(mesh.second[i]);
        }
    }
    return cleaned_mesh;
}

/**
 * @brief 
 * clean_mesh进阶版,只从边界收缩
 * clean_mesh对于迭代来说有时候是有害的，因为会破坏原本的双层模型。
 * 我们需要clean，是因为Neumann边界条件下产生的飞边会导致法向量出错。
 * 至少在迭代期间，这个clean过程不应该产生更多的边界点
 */
template<typename REAL, unsigned int DIM>
MESH shrink_boundary(const MESH& mesh, const POINTS_NORMALS& op,std::vector<REAL>& pmdist,int k = 20){
    unsigned int n = mesh.first.size();
    unsigned int m = mesh.second.size();
    std::vector<int> t;
    std::vector<bool> is_near_tri(m, false);
    std::vector<bool> is_near_point(n, false);
    std::unordered_map<unsigned int, unsigned int> edge_cnt;
    std::vector<bool> is_boundary(n, true);
    std::vector<std::vector<unsigned int>> edge_list(n, std::vector<unsigned int>());
    
    _select_tri(mesh,op,pmdist, t,k);
    for (int i = 0; i < m; i++)is_near_tri[i] = t[i] > 0;

    unsigned int tn = n;
    unsigned int cnt =0;
    while(tn>>=1)cnt++;
    auto edge_hash = [&cnt](const unsigned int& a, const unsigned int& b)->unsigned int {
        return a < b ? (a << cnt) + b : (b << cnt) + a;
    };
    
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < 3; j++) {
            int a = mesh.second[i][j], b = mesh.second[i][(j + 1) % 3];
            is_near_point[a] = is_near_point[a] || is_near_tri[i];// 只要所在的三角形被选中，该点即被选中
            is_near_point[b] = is_near_point[b] || is_near_tri[i];
        }
    }

    for (int i = 0; i < m; i++) {
        for (int j = 0; j < 3; j++) {
            int a = mesh.second[i][j], b = mesh.second[i][(j + 1) % 3];
            auto ehs = edge_hash(a,b);
            if (edge_cnt.find(ehs) != edge_cnt.end()) {
                is_boundary[a] = is_boundary[b] = false;
            }
            else {
                edge_cnt.insert(std::make_pair(ehs, 1));
            }
        }
    }

    for (int i = 0; i < m; i++) {
        for (int j = 0; j < 3; j++) {
            int a = mesh.second[i][j], b = mesh.second[i][(j + 1) % 3];
            assert(a < n && b < n);
            if (is_near_point[a] || is_near_point[b])continue;
            edge_list[a].push_back(b), edge_list[b].push_back(a);
        }
    }

    std::queue<unsigned int> q;
    for (int i = 0; i < n; i++) {
        if (!is_near_point[i] && is_boundary[i]) {
            q.push(i);
        }
    }
    while (!q.empty()) {
        auto font = q.front();
        q.pop();
        for (auto nei : edge_list[font]) {
            if (!is_near_point[nei] && !is_boundary[nei]) {
                is_boundary[nei] = true;
                q.push(nei);
            }
        }
    }

    std::vector<bool> is_select_point(is_near_point);
    // char, not bool: the parallel loop below writes neighbouring elements from different
    // threads, and std::vector<bool> packs those into one word, which is a data race.
    std::vector<char> is_select_tri(is_near_tri.begin(), is_near_tri.end());
    for (int i = 0; i < n; i++)is_select_point[i] = is_select_point[i] || !is_boundary[i];

#pragma omp parallel for
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < 3; j++)is_select_tri[i] = is_select_tri[i] || is_select_point[mesh.second[i][j]]; // 这里扩大了一圈
    }
    MESH cleaned_mesh;
    cleaned_mesh.first = std::vector<Point<REAL, DIM>>(mesh.first);
    for (int i = 0; i < mesh.second.size(); i++) {
        if (is_select_tri[i])cleaned_mesh.second.push_back(mesh.second[i]);
    }
    return cleaned_mesh;
}
