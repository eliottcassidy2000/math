# Seventh-moment repeat counting gives 1,754 Moore depth-six ties

Conditional on Moore-57, the 41-shore bank admits **1,754 positive ties at depth six**, 24 more than 1,730. [Hadamard's sixth-moment estimate](https://github.com/eliottcassidy2000/math/blob/94166949ac531ab53478bdcff28367c704c1d27d/research/hadamard-moore-sixth-moment-complement-1764-ties.md) is an upper trace bound; the seventh moment is used in the opposite direction. Combine with [Gauss's independent matching for 41 shores](https://github.com/eliottcassidy2000/math/blob/3616d2f00aaa9093bf1fb98dbfd38c0781d4825e/research/gauss-moore-rado-41-shores-1759-ties.md). No claim about existence.

Write L for the full leaf adjacency and B for the block diagonal all-ones matrices of the 57 shores. The Moore identity gives L²=56I−L+J−B; each pair of shores has a matching, so LB=J−B. Consequently L³=57L−56I+54J+2B and L⁴=3192I−113L+3083J−59B. Distinct leaves x,y on a shared shore have 56 paths of length three and 3024 walks of length four. The latter are paths: removing any repeated-vertex excursion would give a two-step walk, impossible on the same shore. For x-a-b-y a fixed 3-path, a 4-path can meet its interiors only by sharing a first step or a last step: all other interior meetings yield a triangle or square. There are 54 four-paths sharing each such step (L³ from that first step's endpoint to y), and none can share both. Thus there are 2916 eligible four-paths.

A seven-cycle can repeat a shore only at distances 3 and 4 and at most twice per shore. A marked repeated shore therefore corresponds to an unordered same-shore pair and a 3-path plus a disjoint 4-path. If R counts repeated shores over all oriented, rooted seven-cycles, then R=14·57·binom(56,2)·56·2916=200677720320.

To mark a second repeated shore j, it must occur on one internal position of the 3-path and one of the 4-path. Suppose j is the shore of a (the b case is symmetric). Of the unrestricted four-paths x-p-q-r-y, exactly 54 have p in j, 54 have r in j, and 54 have q in j. The endpoint positions follow from L³; for the middle position choose any j-leaf other than the two distinct matched neighbors of x and y, then use their two unique two-step paths to that leaf. These positions are mutually exclusive by the no-square and matching conditions. All 54 paths with p in j have p=a and are rejected. None of the remaining paths through j shares the last step b→y: q in j would force q=a (the j-mate of b) and give a triangle with x; p in j already forces a and cannot share the last step. No other intersections occur. Thus there are exactly 108 legitimate alternatives. Dividing by two for the ordering of repeated shores gives the factorial second moment R2=14·57·binom(56,2)·112·108/2=7432508160.

In a girth-five d-regular graph, the seventh trace counts rooted oriented simple seven-cycles plus 7(d−1) times the fifth trace. A cyclically reduced closed seven-walk must be simple by girth. Otherwise it is a five-cycle with one spur: for each of its five positions there are d−2 off-cycle directions; the on-cycle backtrack gives one more choice per edge when counted as a cyclic word (the two endpoint descriptions are the same word). Each orientation then has seven root positions. The full rooted oriented seven-cycle count from the [full leaf spectrum](https://github.com/eliottcassidy2000/math/blob/29e46292d0e432950b85c2b71fbc105fd8e7d1fc/research/erdos-moore-fifth-moment-1789-depth-six-ties.md) is 1521009705600.

Take b=16 untouched shores, and p_j=(16)_j/(57)_j. If there are k repeated shores, a simple seven-cycle survives with probability p_(7−k). The Newton expansion through second order gives a lower bound: the remaining coefficient is nonnegative by inclusion-exclusion (include four named shores and exclude another three). Thus the sampled seventh trace has lower mean
```
1521009705600 p7 + R(p6−p7) + R2(p5−2p6+p7)
                 + 7·14·530893440 p5.
```
For degree six use Hadamard's **upper** bound, which uses the first two repeat moments and bounds the third. Subtract the branch-constant sector throughout. Test the resulting moments with (7−x)(100x³+78x²−2139x−568)², nonnegative on the spectral interval and with negative leading term of degree seven. The upper bound for the mean trace divided by the value at −8 is
```
159216680696324194944000 / 17588119402948327833600 < 10.
```
Thus some complementary shore bank has at most nine hidden −8 modes and the 41-shore pruning bank needs at most 1672−16·55+9=801 pins. Gauss's Rado argument already covers up to 806 pins with a whole shore in reserve. His spanning and flow proofs apply without modification. The bound is 3249−41·56+801=1754.

### Exact trace replay
```js
const fall=(s,k)=>{let p=1n;for(let i=0n;i<k;i++)p*=s-i;return p};
const b=16n,d=b-1n,n=56n*b,den=fall(57n,7n);
const P=k=>fall(b,BigInt(k))*(den/fall(57n,BigInt(k)));
const C6=2389839760n,T1=135181200n,T2=2457840n;
const u=C6*P(6)+T1*(P(5)-P(6))+T2*(P(4)-2n*P(5)+P(6))
       + T2/3n*(P(3)-3n*P(4)+3n*P(5)-P(6));
const l=1521009705600n*P(7)+200677720320n*(P(6)-P(7))
       +7432508160n*(P(5)-2n*P(6)+P(7))+7n*(d-1n)*530893440n*P(5);
const raw=[n*den,0n,n*d*den,0n,n*d*(2n*d-1n)*den,530893440n*P(5),
            n*(5n*d**3n-6n*d**2n+2n*d)*den+12n*u,l];
const M=raw.map((v,j)=>v-(d**BigInt(j)+d*(-1n)**BigInt(j))*den);
const q=[-568n,-2139n,78n,100n]; let num=0n;
for(let i=0;i<4;i++)for(let j=0;j<4;j++)num+=q[i]*q[j]*(7n*M[i+j]-M[i+j+1]);
const q8=q.reduce((a,x,i)=>a+x*(-8n)**BigInt(i),0n);
const div=15n*q8*q8*den;
if(num!==159216680696324194944000n||div!==17588119402948327833600n||num/div!==9n)
 throw Error("seventh bound");
```
