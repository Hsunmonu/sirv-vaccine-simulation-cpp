#include <bits/stdc++.h>
using namespace std;

/*
Simple SIRV on an Erdos-Renyi graph:
- N nodes, edge probability p
- Infectiousness beta, recovery gamma
- V0 vaccinated at t=0 chosen by strategy
- Compare strategies: degree, closeness, random, uniform (every k-th node)
*/

struct SimResult {
    vector<array<int,4>> sirv_ts; // S,I,R,V per timestep
};

static mt19937 rng((uint32_t)chrono::high_resolution_clock::now().time_since_epoch().count());

vector<vector<int>> make_graph(int N, double p){
    vector<vector<int>> g(N);
    for(int i=0;i<N;i++){
        for(int j=i+1;j<N;j++){
            if(std::bernoulli_distribution(p)(rng)){
                g[i].push_back(j); g[j].push_back(i);
            }
        }
    }
    return g;
}

vector<int> degree_order(const vector<vector<int>>& g){
    int N=g.size();
    vector<pair<int,int>> deg;
    for(int i=0;i<N;i++) deg.push_back({-(int)g[i].size(), i});
    sort(deg.begin(), deg.end());
    vector<int> order; order.reserve(N);
    for(auto &d:deg) order.push_back(d.second);
    return order;
}

vector<int> closeness_order(const vector<vector<int>>& g){
    int N=g.size();
    vector<pair<double,int>> score; score.reserve(N);
    vector<int> dist(N);
    for(int s=0;s<N;s++){
        fill(dist.begin(), dist.end(), -1);
        queue<int>q; q.push(s); dist[s]=0;
        long long sum=0;
        while(!q.empty()){
            int u=q.front(); q.pop();
            for(int v:g[u]) if(dist[v]==-1){
                dist[v]=dist[u]+1;
                sum += dist[v];
                q.push(v);
            }
        }
        double clos = (sum>0)? 1.0 / (double)sum : 0.0;
        score.push_back({-clos, s}); // negative for ascending sort
    }
    sort(score.begin(), score.end());
    vector<int> order; order.reserve(N);
    for(auto &p:score) order.push_back(p.second);
    return order;
}

enum Strat { DEGREE, CLOSENESS, RANDOM, UNIFORM };

SimResult run_sim(const vector<vector<int>>& g, int T, double beta, double gamma, Strat strat, int V0){
    int N=g.size();
    // 0=S,1=I,2=R,3=V
    vector<int> state(N,0);
    // Vaccinate initial set
    vector<int> order;
    if(strat==DEGREE) order = degree_order(g);
    else if(strat==CLOSENESS) order = closeness_order(g);
    else if(strat==RANDOM){
        order.resize(N); iota(order.begin(), order.end(), 0);
        shuffle(order.begin(), order.end(), rng);
    } else { // UNIFORM
        order.resize(N); iota(order.begin(), order.end(), 0);
    }
    for(int i=0;i<min(V0,N);i++){
        int v = (strat==UNIFORM)? order[(i*max(1,N/max(1,V0)))%N] : order[i];
        state[v]=3;
    }
    // Seed infections among non-V
    for(int i=0,seeded=0;i<N && seeded<max(1,N/50); i++){
        if(state[i]==0){ state[i]=1; seeded++; }
    }

    SimResult res;
    for(int t=0;t<=T;t++){
        array<int,4> c={0,0,0,0};
        for(int x:state) c[x]++;
        res.sirv_ts.push_back(c);
        if(t==T) break;

        vector<int> next = state;
        for(int u=0;u<N;u++){
            if(state[u]==1){ // infected
                // recover
                if(bernoulli_distribution(gamma)(rng)){
                    next[u]=2; continue;
                }
                // infect neighbors
                for(int v: g[u]){
                    if(state[v]==0 && bernoulli_distribution(beta)(rng)){
                        next[v]=1;
                    }
                }
            }
        }
        state.swap(next);
    }
    return res;
}

void write_csv(const string& path, const vector<array<int,4>>& ts){
    ofstream out(path);
    out << "t,S,I,R,V\n";
    for(int t=0;t<(int)ts.size();t++){
        out << t << "," << ts[t][0] << "," << ts[t][1] << "," << ts[t][2] << "," << ts[t][3] << "\n";
    }
}

int main(int argc, char** argv){
    int N = 150;
    double p = 0.03;
    double beta = 0.18;
    double gamma = 0.06;
    int T = 60;
    int seed = 42;
    if(argc>=7){
        N = stoi(argv[1]);
        p = stod(argv[2]);
        beta = stod(argv[3]);
        gamma = stod(argv[4]);
        T = stoi(argv[5]);
        seed = stoi(argv[6]);
    }
    rng.seed(seed);
    auto g = make_graph(N, p);
    int V0 = max(1, N/10);

    vector<pair<Strat,string>> strategies = {
        {DEGREE, "degree"},
        {CLOSENESS, "closeness"},
        {RANDOM, "random"},
        {UNIFORM, "uniform"}
    };

    system("mkdir -p results >/dev/null 2>&1");

    for(auto &st: strategies){
        auto res = run_sim(g, T, beta, gamma, st.first, V0);
        write_csv("results/series_" + st.second + ".csv", res.sirv_ts);
    }

    cout << "Simulation complete. CSVs in results/." << endl;
    return 0;
}
