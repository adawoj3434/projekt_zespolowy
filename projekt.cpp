#include <iostream>
#include <vector>
#include <queue>
#include <limits>
#include <climits>
#include <algorithm>
#include <cmath>
#include <cassert>
#include <chrono>
#include <random>

using namespace std;
using namespace std::chrono;

// STRUKTURA GRAFU
struct Edge { int to; double weight; };
struct Graph {
    int n;
    vector<vector<Edge>> adj;
    Graph(int nodes) : n(nodes), adj(nodes) {}
    void addEdge(int u, int v, double w = 1.0, bool undirected = true) {
        adj[u].push_back({ v,w });
        if (undirected) adj[v].push_back({ u,w });
    }
};
// BFS
struct BFSResult { vector<int> path; int visitedCount; };
BFSResult bfsShortestPath(const Graph& g, int start, int goal) {
    vector<int> dist(g.n, INT_MAX), parent(g.n, -1);
    vector<bool> visited(g.n, false);
    queue<int> q;
    int visitedCount = 0;
    dist[start] = 0; visited[start] = true; q.push(start); visitedCount++;
    while (!q.empty()) {
        int u = q.front(); q.pop();
        if (u == goal) break;
        for (auto& e : g.adj[u]) {
            int v = e.to;
            if (!visited[v]) {
                dist[v] = dist[u] + 1;
                parent[v] = u;
                visited[v] = true;
                q.push(v);
                visitedCount++;
            }
        }
    }
    vector<int> path;
    if (dist[goal] == INT_MAX) return { path,visitedCount };
    for (int v = goal; v != -1; v = parent[v]) path.push_back(v);
    reverse(path.begin(), path.end());
    return { path,visitedCount };
}
// Dijkstra
struct DijkstraResult { vector<int> path; int visitedCount; };
DijkstraResult dijkstra(const Graph& g, int start, int goal) {
    vector<double> dist(g.n, numeric_limits<double>::infinity());
    vector<int> parent(g.n, -1);
    vector<bool> visited(g.n, false);
    priority_queue<pair<double, int>, vector<pair<double, int>>, greater<>> pq;
    int visitedCount = 0;
    dist[start] = 0.0; pq.push({ 0.0,start });
    while (!pq.empty()) {
        pair<double, int> top = pq.top();
        pq.pop();
        double d = top.first;
        int u = top.second;

        if (visited[u]) continue;
        visited[u] = true; visitedCount++;
        if (u == goal) break;
        for (auto& e : g.adj[u]) {
            int v = e.to; double w = e.weight;
            if (dist[u] + w < dist[v]) { dist[v] = dist[u] + w; parent[v] = u; pq.push({ dist[v],v }); }
        }
    }
    vector<int> path;
    if (dist[goal] == numeric_limits<double>::infinity()) return { path,visitedCount };
    for (int v = goal; v != -1; v = parent[v]) path.push_back(v);
    reverse(path.begin(), path.end());
    return { path,visitedCount };
}
// A*
struct Node { int id; double f; bool operator>(const Node& o) const { return f > o.f; } };
struct AStarResult { vector<int> path; int visitedCount; };
double manhattan(pair<int, int> a, pair<int, int> b) { return abs(a.first - b.first) + abs(a.second - b.second); }
AStarResult astar(const Graph& g, int start, int goal, const vector<pair<int, int>>& coords) {
    vector<double> g_score(g.n, numeric_limits<double>::infinity());
    vector<int> parent(g.n, -1);
    vector<bool> visited(g.n, false);
    priority_queue<Node, vector<Node>, greater<Node>> pq;
    int visitedCount = 0;
    g_score[start] = 0.0;
    pq.push({ start,manhattan(coords[start],coords[goal]) });
    while (!pq.empty()) {
        Node current = pq.top(); pq.pop();
        int u = current.id;
        if (visited[u]) continue;
        visited[u] = true; visitedCount++;
        if (u == goal) break;
        for (auto& e : g.adj[u]) {
            int v = e.to;
            double tentative_g = g_score[u] + e.weight;
            if (tentative_g < g_score[v]) { g_score[v] = tentative_g; parent[v] = u; pq.push({ v,g_score[v] + manhattan(coords[v],coords[goal]) }); }
        }
    }
    vector<int> path;
    if (g_score[goal] == numeric_limits<double>::infinity()) return { path,visitedCount };
    for (int v = goal; v != -1; v = parent[v]) path.push_back(v);
    reverse(path.begin(), path.end());
    return { path,visitedCount };
}
// LICZENIE KOSZTU
double pathCost(const vector<int>& path, const Graph& g) {
    double cost = 0.0;
    for (size_t i = 1;i < path.size();++i) {
        int u = path[i - 1], v = path[i]; bool found = false;
        for (auto& e : g.adj[u]) if (e.to == v) { cost += e.weight; found = true; break; }
        assert(found);
    }
    return cost;
}
// TWORZENIE SIATKI Z LOSOWYMI WAGAMI
Graph createWeightedGrid(int rows, int cols, vector<pair<int, int>>& coords) {
    int n = rows * cols;
    Graph g(n);
    coords.resize(n);
    vector<double> weights(n);
    for (int i = 0;i < n / 3;++i) weights[i] = 1.0;
    for (int i = n / 3;i < 2 * n / 3;++i) weights[i] = 3.0;
    for (int i = 2 * n / 3;i < n;++i) weights[i] = 5.0;
    random_device rd; mt19937 rng(rd()); shuffle(weights.begin(), weights.end(), rng);
    for (int i = 0;i < rows;++i) {
        for (int j = 0;j < cols;++j) {
            int id = i * cols + j; coords[id] = { i,j };
            if (i < rows - 1) { int v = (i + 1) * cols + j; double w = (weights[id] + weights[v]) / 2.0; g.addEdge(id, v, w); }
            if (j < cols - 1) { int v = i * cols + (j + 1); double w = (weights[id] + weights[v]) / 2.0; g.addEdge(id, v, w); }
        }
    }
    return g;
}
void runTest(int rows, int cols) {
    cout << "-----------------------------\n";
    cout << "Test dla siatki: " << rows << "x" << cols << "\n";
    vector<pair<int, int>> coords;
    Graph g = createWeightedGrid(rows, cols, coords);

    int start_fixed = 0;
    int goal_fixed = rows * cols - 1;
    cout << "Deterministyczny test: Start=" << start_fixed << ", Goal=" << goal_fixed << "\n";

    auto t1 = high_resolution_clock::now();
    auto bfs_res = bfsShortestPath(g, start_fixed, goal_fixed);
    auto t2 = high_resolution_clock::now();

    auto t3 = high_resolution_clock::now();
    auto dij_res = dijkstra(g, start_fixed, goal_fixed);
    auto t4 = high_resolution_clock::now();

    auto t5 = high_resolution_clock::now();
    auto astar_res = astar(g, start_fixed, goal_fixed, coords);
    auto t6 = high_resolution_clock::now();

    cout << "BFS: path length=" << bfs_res.path.size()
        << ", path cost=" << pathCost(bfs_res.path, g)
        << ", visited=" << bfs_res.visitedCount
        << ", time=" << duration_cast<milliseconds>(t2 - t1).count() << " ms\n";

    cout << "Dijkstra: path length=" << dij_res.path.size()
        << ", path cost=" << pathCost(dij_res.path, g)
        << ", visited=" << dij_res.visitedCount
        << ", time=" << duration_cast<milliseconds>(t4 - t3).count() << " ms\n";

    cout << "A*: path length=" << astar_res.path.size()
        << ", path cost=" << pathCost(astar_res.path, g)
        << ", visited=" << astar_res.visitedCount
        << ", time=" << duration_cast<milliseconds>(t6 - t5).count() << " ms\n";

    random_device rd;
    mt19937 gen(rd());
    uniform_int_distribution<int> dist(0, rows * cols - 1);
    int start_rand = dist(gen);
    int goal_rand = dist(gen);
    while (goal_rand == start_rand) goal_rand = dist(gen);

    cout << "Losowy test: Start=" << start_rand << ", Goal=" << goal_rand << "\n";

    auto t7 = high_resolution_clock::now();
    auto bfs_res2 = bfsShortestPath(g, start_rand, goal_rand);
    auto t8 = high_resolution_clock::now();

    auto t9 = high_resolution_clock::now();
    auto dij_res2 = dijkstra(g, start_rand, goal_rand);
    auto t10 = high_resolution_clock::now();

    auto t11 = high_resolution_clock::now();
    auto astar_res2 = astar(g, start_rand, goal_rand, coords);
    auto t12 = high_resolution_clock::now();

    cout << "BFS: path length=" << bfs_res2.path.size()
        << ", path cost=" << pathCost(bfs_res2.path, g)
        << ", visited=" << bfs_res2.visitedCount
        << ", time=" << duration_cast<milliseconds>(t8 - t7).count() << " ms\n";

    cout << "Dijkstra: path length=" << dij_res2.path.size()
        << ", path cost=" << pathCost(dij_res2.path, g)
        << ", visited=" << dij_res2.visitedCount
        << ", time=" << duration_cast<milliseconds>(t10 - t9).count() << " ms\n";

    cout << "A*: path length=" << astar_res2.path.size()
        << ", path cost=" << pathCost(astar_res2.path, g)
        << ", visited=" << astar_res2.visitedCount
        << ", time=" << duration_cast<milliseconds>(t12 - t11).count() << " ms\n";
}
void runBenchmarkMode() {
    runTest(100, 100);
    runTest(500, 500);
    runTest(1000, 1000);
}
void runInteractiveMode() {
    int rows, cols, startNode, goalNode;
    cout << "Podaj liczbe wierszy i kolumn (np. 10 10): ";
    cin >> rows >> cols;
    vector<pair<int, int>> coords;
    Graph g = createWeightedGrid(rows, cols, coords);

    cout << "Graf wygenerowany (Wezly 0 do " << rows * cols - 1 << ")\n";
    cout << "Podaj wezel startowy i koncowy: ";
    cin >> startNode >> goalNode;

    auto t1 = high_resolution_clock::now();
    auto bfs_res = bfsShortestPath(g, startNode, goalNode);
    auto t2 = high_resolution_clock::now();

    auto t3 = high_resolution_clock::now();
    auto dij_res = dijkstra(g, startNode, goalNode);
    auto t4 = high_resolution_clock::now();

    auto t5 = high_resolution_clock::now();
    auto astar_res = astar(g, startNode, goalNode, coords);
    auto t6 = high_resolution_clock::now();

    cout << "Wyniki dla trybu interaktywnego:\n";
    cout << "BFS: path length=" << bfs_res.path.size()
        << ", path cost=" << pathCost(bfs_res.path, g)
        << ", visited=" << bfs_res.visitedCount
        << ", time=" << duration_cast<milliseconds>(t2 - t1).count() << " ms\n";

    cout << "Dijkstra: path length=" << dij_res.path.size()
        << ", path cost=" << pathCost(dij_res.path, g)
        << ", visited=" << dij_res.visitedCount
        << ", time=" << duration_cast<milliseconds>(t4 - t3).count() << " ms\n";

    cout << "A*: path length=" << astar_res.path.size()
        << ", path cost=" << pathCost(astar_res.path, g)
        << ", visited=" << astar_res.visitedCount
        << ", time=" << duration_cast<milliseconds>(t6 - t5).count() << " ms\n";
}
int main(int argc, char* argv[]) {
    cout << "1. Uruchom benchmarki (z raportu)\n";
    cout << "2. Tryb interaktywny\n";
    int choice;
    if (cin >> choice) {
        if (choice == 1) runBenchmarkMode();
        else runInteractiveMode();
    }
    system("pause");
    return 0;
}