# The exact arc-reversal distance to 458,759 is two

**PROVED using a finite-exact lower bound.** Among tournaments of all orders with $458759=7\cdot65537$ directed Hamiltonian paths, the minimum number of arc reversals needed to reach one from a circular tournament is **two**. Two disjoint arcs suffice on a literal 13-site positive $-17$ shadow. The all-order exclusion of circular boards and their single reversals gives the matching lower bound. [Circular heights](CIRCULAR-HEIGHTS.md) · [One-edit inverse theorem](ONE-EDIT.md)

**FINITE-EXACT.** Thirteen is the first possible order for two disjoint reversals to this target. Up to relabeling, converse, and interchanging the two edits, there is exactly one such marked witness at that order. The [incident-edit census](ONE-EDIT.md) gives minimum four if every revised arc must share a site, so no two-incident-edit case competes with this minimum.

## The two disjoint interventions

Take $q=65537$, $d=39$ and 13 consecutive seven-odd-step samples, labeled by time starting at zero. A positive ordinary starting integer is $51202\cdot2^{133}-17$. Its sample displacements from $-17$ are $39\cdot61090^j\bmod q$. The arc faces from $i$ to $j$ when the positive circular displacement from $i$ to $j$ is at most 32768. This is a literal window with the usual $-17$ valuation word. [Positive shadow construction](../fermat_signed_collatz_triangle_probe_20261202/RETURNS.md)

Reverse $e=5\to10$ and $f=12\to11$. The four Hamiltonian heights form the following square.

| First condition | $f$ unchanged | $f$ reversed |
|---|---:|---:|
| $e$ unchanged | 496,615 | 439,101 |
| $e$ reversed | 512,213 | **458,759** |

Taking $e$ first removes 58,220 paths and creates 73,818. The subsequent reversal of $f$ removes 94,096 and creates 40,642, a final subtraction of 53,454. Reversing $f$ first removes 93,508 and creates 35,994. The subsequent reversal of $e$ removes 50,360 and creates 70,018. The operations commute on the adjacency matrix. The mixed difference in the path count is $458759-512213-439101+496615=4060$, so adding the two original changes would underestimate the final height by 4,060.

The chronological labels in projective order are $0,7,12,9,8,2,10,4,11,3,1,5,6$. The first edited pair separates 4 and 7 other sites; the second separates 5 and 6. Individually the two edits therefore create 28 and 30 forbidden four-site configurations. The canonical odd mark word is 239, with marked positions $\{0,1,2,3,5,6,7\}$ in its 13-cycle. Its dihedral stabilizer is trivial. The labeled raw cut entropy table recovers the circle and these marks up to converse, which fixes the full square of heights. [One-reversal geometry](DIRECT.md) · [Raw-entropy reconstruction](../fermat_signed_collatz_triangle_probe_20261202/ROUND.md)

## Why the minimum-order witness is unique

Orders through nine satisfy $H\le9!<458759$. At orders 10 through 13 the literal $-17$ windows realize every odd bracelet of marked projective edges. Those bracelets classify all circular tournaments up to relabeling and converse. If one of the two edited pairs is a projective neighbor, perform it first. The intermediate tournament is circular, and the global single-edit exclusion then rules out the target. Thus it suffices to consider unordered matchings of two pairs, neither a projective neighbor. [Complete literal bracelet census](WINDOW.md) · [Single-edit exclusion](ONE-EDIT.md)

Their number per bracelet is
\[
 3\binom n4-n\binom{n-2}{2}+\frac{n(n-3)}2.
\]
The first term counts all two-edge matchings. Remove those containing a designated cycle edge and correct the double removal when both edges are cycle edges. Every successful marked board has a relabeling or converse on the chosen representative. The sole successful address among those representatives settles uniqueness under the stated equivalences.

| Order | All circular types | Disjoint non-neighbor matchings tested | Target hits |
|---:|---:|---:|---:|
| 10 | 34 | 13,090 | 0 |
| 11 | 63 | 40,194 | 0 |
| 12 | 102 | 101,898 | 0 |
| 13 | 190 | 284,050 | 1 |

## Reproduction

From this directory the following commands append the census driver below to the existing subset-DP implementation, compile, and run it. The driver rebuilds the final adjacency on each hit and recomputes its height.

~~~sh
python3 - <<'PY' > /tmp/shadow-disjoint-census.cpp
from pathlib import Path
base = Path("window_check.cpp").read_text().split("int main(int argc,char** argv)")[0]
driver = Path("DISTANCE.md").read_text().split("\n~~~cpp\n")[1].split("\n~~~")[0]
print(base, driver, sep="\n")
PY
c++ -O3 -std=c++17 /tmp/shadow-disjoint-census.cpp -o /tmp/shadow-disjoint-census
/tmp/shadow-disjoint-census
~~~

~~~cpp
int main() {
    const std::array<int,4> types={34,63,102,190};
    const std::array<int,4> totals={13090,40194,101898,284050};
    for(int n=10;n<=13;++n) {
        std::map<int,int> representatives;
        for(int d=1;d<=q/2;++d)
            representatives.emplace(bracelet(n,markings(points(n,d))),d);
        int abstract_types=0;
        for(int w=0;w<(1<<n);++w)
            abstract_types+=(__builtin_popcount(w)%2 && bracelet(n,w)==w);
        require(int(representatives.size())==types[n-10] &&
                abstract_types==types[n-10],"all circular types");
        int tested=0,hits=0;
        for(auto [w,d]:representatives) {
            auto sites=points(n,d);
            auto source=rows(sites);
            std::vector<int> order(n),position(n);
            std::iota(order.begin(),order.end(),0);
            std::sort(order.begin(),order.end(),[&](int a,int b) {
                return 2*sites[a]%q<2*sites[b]%q;
            });
            for(int i=0;i<n;++i) position[order[i]]=i;
            std::vector<std::pair<int,int>> edges;
            for(int i=0;i<n;++i) for(int j=i+1;j<n;++j) {
                int gap=std::abs(position[i]-position[j]);
                if(gap!=1 && gap!=n-1) edges.push_back({i,j});
            }
            for(std::size_t a=0;a<edges.size();++a) {
                auto [i,j]=edges[a];
                auto first=source;
                first[i]^=1u<<j;
                first[j]^=1u<<i;
                EndpointDP dp(first);
                auto use=dp.contacts();
                for(std::size_t b=a+1;b<edges.size();++b) {
                    auto [k,l]=edges[b];
                    if(k==i || k==j || l==i || l==j) continue;
                    if(!(first[k]>>l&1)) std::swap(k,l);
                    ++tested;
                    if(dp.height-use[k*n+l]+use[l*n+k]!=458759) continue;
                    ++hits;
                    auto both=first;
                    both[k]^=1u<<l;
                    both[l]^=1u<<k;
                    require(EndpointDP(both).height==458759,"edited height");
                    require(n==13 && w==239 && d==39 && i==5 && j==10 &&
                            k==12 && l==11,"marked witness");
                    EndpointDP original(source);
                    auto old=original.contacts();
                    require(original.height==496615 && dp.height==512213 &&
                            old[i*n+j]==58220 && old[j*n+i]==73818 &&
                            old[k*n+l]==93508 && old[l*n+k]==35994 &&
                            use[k*n+l]==94096 && use[l*n+k]==40642,"first route");
                    auto other=source;
                    other[k]^=1u<<l;
                    other[l]^=1u<<k;
                    EndpointDP alt(other);
                    auto usage=alt.contacts();
                    require(alt.height==439101 && usage[i*n+j]==50360 &&
                            usage[j*n+i]==70018,"second route");
                }
            }
        }
        require(tested==totals[n-10] && hits==(n==13),"census");
        std::cout<<n<<" sites, "<<tested<<" matchings, "<<hits<<" hits\n";
    }
}
~~~

The endpoint-product identity evaluates the arc usage on each of the four boards. [Path decomposition](DIRECT.md)

The literal integer trajectory can also be checked independently.

~~~python
q = 65537
x = 51202 * 2**133 - 17
for j in range(13):
    assert (x+17) % q == 39*pow(61090,j,q) % q
    if j < 12:
        for _ in range(7):
            y = 3*x+1
            x = y // (y & -y)
~~~
