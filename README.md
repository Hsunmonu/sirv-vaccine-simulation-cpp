# SIRV Vaccine Distribution Simulation (C++)

Agent-based SIRV model on a random graph comparing vaccination strategies:
- **Degree** (highest degree nodes first)
- **Closeness** (highest closeness centrality first)
- **Random**
- **Uniform** (vaccinate every k-th node deterministically)

Outputs CSV time series for S, I, R, V per step and a summary table.

## Build & Run

```bash
mkdir -p build && g++ -std=c++17 -O2 src/main.cpp -o build/sirv && ./build/sirv
# Optional custom args
./build/sirv 200 0.02 0.20 0.05 50 12345
#           N    p    beta gamma  T   seed
```

Results are written under `results/`.
