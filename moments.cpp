// Integer Pauli moments of -4H through degree 36.
// S3 orbits of virtual bond colors on paths and cycles.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using U = std::uint64_t;
struct Word {
    U lo{}, mid{}, hi{};
    Word neg() const {
        return {0-lo, ~mid + (lo==0), ~hi + (lo==0 && mid==0)};
    }
    void add(Word b) {
        U carry = (lo + b.lo < lo);
        lo += b.lo;
        hi += b.hi + (mid + b.mid < mid);
        mid += b.mid;
        hi += (mid + carry < mid);
        mid += carry;
    }
};
constexpr int K = 36;

void moments(int m, bool ring) {
    // m free virtual colors, zero color fixed at the wrap bond.
    int n = 1 << (2*m);
    std::vector<int> ids(n), reps;
    for (int i=0; i<n; ++i) {
        if (ids[i]) continue;
        reps.push_back(i);
        std::array<int,4> p{0,1,2,3};
        do {
            int v=0;
            for (int j=0; j<m; ++j) v |= p[(i>>(2*j))&3] << (2*j);
            ids[v]=int(reps.size());
        } while (std::next_permutation(p.begin()+1,p.end()));
    }
    const int count = int(reps.size());
    std::vector<int> links, row{0};
    for (int v: reps) {
        auto color = [=](int j) {
            if (j==m || j==-1) return 0;
            return (v>>(2*(j%(m+1))))&3;
        };
        for (int j=0; j<m+int(ring); ++j) {
            int d = color(j-1)^color(j+1), w=color(j-1)^color(j);
            for (int a=1; a<=3; ++a) {
                if (d!=0 && d!=a) continue;
                int s=(d==0 && w!=0 && w!=a) ? 1 : -1;
                int shift = j==m ? a*((n-1)/3) : (a<<(2*j));
                links.push_back(s * ids[v^shift]);
            }
        }
        row.push_back(int(links.size()));
    }
    std::vector<int> targets;
    for (int v: reps)
        if (ring || ((v & 3)==0 && v < n/4)) targets.push_back(v);
    std::cout << m << ' ' << ring << ' ' << targets.size() << '\n';
    for (int v: targets) std::cout << (ring ? v : v/4) << ' ';
    std::cout << "\n" << std::hex;
    std::vector<Word> x(count+1), y(count+1);
    x[1].lo=1;
    for (int k=0; k<=K; ++k) {
        for (int v: targets) {
            auto a=x[ids[v]];
            std::cout << a.lo << ' ' << a.mid << ' ' << a.hi << ' ';
        }
        std::cout << '\n';
        if (k==K) break;
        for (int i=0; i<count; ++i) {
            Word w;
            for (int j=row[i]; j<row[i+1]; ++j) {
                int t=links[j];
                w.add(t>0 ? x[t] : x[-t].neg());
            }
            y[i+1]=w;
        }
        x.swap(y);
    }
    std::cout << std::dec;
}

int main() {
    std::ios::sync_with_stdio(false);
    for (int m=1; m<=11; ++m) moments(m,false);
    for (int L: {4,6,8}) moments(L-1,true);
}
