# 1, 2, 4, 24, 88, 288: blue-loop terraces as digit clocks

**PROVED:** every even blue-loop endpoint is strong and has the maximum
possible number of cyclic triangles; a same-terrace score-bit inverse
and an all-order exponential lower bound; a base-independent digit
decoder with a sharp binary prime exception; and a restriction on
possible transport collisions. **FINITE-EXACT:** further loop counts
by cyclic transport and an exact finite centralizer test. This is
about blue self-lines in the pinned-path metagraph. These integers are
not Hamilton-path counts of the underlying tournaments.

## 1. Which objects the six numbers count

Use the [even/odd shell and terrace classification](metagraph_even_odd_shell_terraces_20261209/README.md)
as input. At order \(2k\) pin the directed spanning path on labels
\(0,\ldots,2k-1\). Let \(F\) be the set of its consecutive pairs,
\(\rho(i)=2k-1-i\) the reversal of labels, and \(\iota T\) the
tournament obtained by reversing all **off-path** comparisons.
A blue endpoint has anti-involution \(\rho\), and its blue line is a
loop when \(T\) and \(\iota T\) give the same converse-folded ordinary
class. The cited classification says a commuting transport
\(\tau:T\longrightarrow T^F=(\iota T)^{\rm op}\) is a full
\(2k\)-cycle, \(\tau^k=\rho\). In its circular coordinates, start
the first-half spine at phase \(x_0=0\), and let
\(x_0,\ldots,x_{k-1}\) be its remaining phases. The first-half
spine steps have all signed absolute sizes \(1,\ldots,k-1\) once;
the folded phases \(x_i\bmod k\) are distinct. This characterizes
all eligible transports. Odd orders have no blue loops.

A normalized cyclic terrace in \(\mathbb Z/k\) lists its residues
starting at 0, with each circular distance class \(\{d,k-d\}\)
occurring twice, except the single midpoint class when \(k\) is
even, which occurs once. See the [graceful cyclic-terrace construction](https://ajc.maths.uq.edu.au/pdf/51/ajc_v51_p243.pdf).
A terrace has \(2^{\lfloor k/2\rfloor}\) signed lifts. The six
counts at orders \(4,6,8,10,12,14\) thus separate into base counts
\(1,2,2,12,22,72\), lift multiplicities \(2,2,4,4,8,8\), and
division by the two antipodal endpoints. This uses that the
commuting-transport multiplicity of each endpoint presentation is
one in the stated range. In particular 88 to 288 is a change in
the base terrace count, not a digit duplication rule.

## 2. A loop is on the top triangle terrace, not the first one

Use the circular coordinate in which \(\tau\) advances by one,
with the named first endpoint at 0 and its mirror at \(k\). If
\(D(x)\) is the outdegree in \(T\), reversal of the pinned path
changes just the degrees at its endpoints, by \(-1\) and \(+1\).
The transport then gives
\[
 D(x)-D(x-1)=[x=0]-[x=k].
\]
It follows from the average degree and the two equal semicircles that
\[
 D(x)=\begin{cases}k&0\le x<k,\\k-1&k\le x<2k.\end{cases}
\]
This is an exact score arrangement in the transport's coordinates,
not merely a histogram. In particular \(T\) is strong for \(k\ge2\):
if it had distinct first and last SCCs, the high/low bounds would
force each of them to have at least \(k\) vertices. They would both
have size \(k\), but then some vertex in the first block wins once
inside it and against all \(k\) vertices in the last, a contradiction.

For any tournament \(c_3=\binom{n}{3}-\sum_v\binom{D(v)}2\).
Convexity under the degree sum shows the displayed two-value score
multiset uniquely minimizes the sum on \(2k\) sites. Thus every loop
endpoint attains the global triangle maximum
\[
c_3^{\max}(2k)=\frac{k(k^2-1)}3=2T_{k-1},\qquad
c_3^{\max}(2k+1)=\frac{k(k+1)(2k+1)}6=\sum_{j=1}^k j^2.
\]
Here \(T_{k-1}=\binom{k+1}3\) is tetrahedral. For the odd extremum
the constant degree \(k\) is attained by an odd circular tournament.
In fact the jumps from \(2k-1\) to \(2k\) to \(2k+1\) are
\(k(k-1)/2\) and \(k(k+1)/2\). This is a genuine square-pyramidal /
tetrahedral split, not a new additive Pollock theorem. It connects
the evenly spaced score moment with the [4D simplex boundary dictionary](pollock_4d_marked_boundaries_dyadic_repairs_local_16cell_20261209.md).
It also distinguishes two previously named terraces: the
[backward-chain first strong terrace](session337_rooted_line_surfaces_20261114/TERRACE.md)
minimizes cyclic triangles among strong tournaments; these loops
maximize them. The [two-port gap inverse](chanpak_tangent_survey_20261115/TERRACE_PORT_INVERSE.md)
acts on the former and cannot simply be substituted for the
cyclic-distance inverse at the latter.

Zero triangle change is necessary but not sufficient for a loop
(the inherited order-six neutral nonloop has six triangles; the
maximum is eight). Even at the maximum, knowing the second moment
does not fix \(H\): at order six the two loop counts have different
heights 41 and 45, while the same exact triangle total is eight.
This gives a second witness, of a different type, to the need for
arrangement beyond separate scalar histograms in the
[even/odd count buckets](chanpak_even_odd_order_bucket_arrangement_20261209.md).

## 3. The score sheet holds exactly the lift digits

Fix a base normalized terrace and one reference lift. For a second
lift put \(z_i=1\) if the sheet of its \(i\)-th site differs from
that of the reference and 0 otherwise (\(z_0=0\)). By the score
theorem these sheet bits are obtainable by reading the outdegrees
of the **named** first-half spine vertices. Let \(w_i=z_{i-1}+z_i\)
over \(\mathbb F_2\). A lifted step has two possibilities differing
by \(k\) modulo \(2k\), and \(w_i\) says whether it was changed.

* For a distance class \(\{d,k-d\}\) with distinct members, the two
  occurrence bits must agree: switching just one duplicates a distance
  and loses the other. Switching both swaps their distances.
* The midpoint class, if present, has one occurrence and its bit is
  free (switching negates that step without changing its absolute size).

These are all constraints: a projected terrace already has all \(k\)
different projected vertices, so no extra partial-sum collision is
possible. Therefore the possible relative score words are a binary
linear code of dimension \(\lfloor k/2\rfloor\). Its generators are
interval indicators from the first occurrence of a distance class up
to but not including the second, and a terminal interval for the
midpoint. Conversely, recording the derivative at the first occurrence
of each class (one bit per class) is a minimal fixed-length decoder
for the lifts of this **given** base. This is stronger than sorting
score flags. Like the [three-bit Ferrers selector](square15_golden_seams_zeckendorf_three_bit_selector_20261209.md)
or the [six-probe Rule 30 chamber](rule30_metagraph_six_cycle_probe_chamber_20261209.md),
it retains boundary probes, but here the pairing constraints make
them literally a linear code. No equality of the three dynamics is
claimed. At \(k=6,7\) there really are three free bits for every base,
exactly the factor eight before the antipodal division.

**No two lifts of the same normalized terrace give the same named
endpoint:** the folded residues and the observed score flags
reconstruct every \(x_i\), hence \(\tau\). There is also an
all-order count consequence without a rigidity hypothesis.
At \(\iota T=(T^F)^{\rm op}\) the score flags of both endpoints stay
the same, while those of all interior vertices complement.
If in one fixed terrace bank two words are antipodal, the difference
between their first-half score words is therefore 1 at all \(i>0\).
Its derivative has only the first bit nonzero. This is impossible
unless the first step is the unpaired midpoint. For the ordinary
zigzag terrace \(0,k-1,1,k-2,\ldots\), the first circular distance
is 1, not the midpoint for \(k\ge3\). Hence **for every \(k\ge3\)
there are at least \(2^{\lfloor k/2\rfloor}\) distinct actual blue
loops at order \(2k\)**. They are distinct lines, whether or not
they all lie on different class nodes. Duplication of transports,
when possible, must be sought across different base terraces.



There are \(2^{(k-1)^2-1}\) blue lines at order \(2k\): the
\((k-1)^2\) free reflected off-spine bit orbits give that exponent
after the antipodal pair identification. The normalized terrace
count is at most \((k-1)!\). Therefore the lower bound and the
transport upper bound squeeze the logarithm of the fraction that
are loops to \(-k^2+O(k\log k)\) in base 2, without an all-order
rigidity result. The exact maximum triangle order and exponentially
growing absolute count coexist with a rapidly thinning loop bucket.

## 4. A repunit clock decodes the forced orientations

For \(1\le d\le k\) let \(b_d(x)\) be the bit for \(x\to x+d\) in
the circle (\(d=k\) uses both ordered readings of a diameter).
The transport relation gives
\[
 b_d(x)-b_d(x-1)\quad\hbox{nonzero precisely at two antipodal phases}
\]
at the unique folded spine defect for distance \(d\), with values
\(1,-1\). Thus every row consists of **one run of \(k\) ones and one
run of \(k\) zeros**, starting at an address \(s_d\) for its ones.
For a positive first-half step \(x\to y=x+d\), \(s_d=x\); for a
negative step \(x\to y=x-d\), \(s_d=y+k\); for the central edge
\(s_k=x_{k-1}\). Decode by \(b_d(x)=[(x-s_d)\bmod 2k<k]\).
Conversely its two transitions reconstruct the marked spine pair
and its mirror for every distance. Hence the complete \(k\)-phase
tuple plus the labelled circular frame stores the entire tournament
and its pinned path. A bag of phase digits does not.

For any integer base \(B\ge2\) use digit \(B-1\) for a one and 0
for a zero. A maximally filled block of length \(k\) is \(B^k-1\);
choosing units-first digit positions, its rotations are
\[
 W_s\equiv(B^k-1)B^s\pmod{B^{2k}-1}.
\]
Divide this entire orbit by the common divisor \(B^k-1\): the phase
group is exactly multiplication by \(B\) modulo \(B^k+1\).
Its order is \(2k\): if the order divided \(2k\) properly it would
be at most \(k\), and \(0<B^j-1<B^k+1\) for \(j\le k\).
The half-turn is \(-1\), i.e. digit complement on the original
word. In printed decimal, \(1/(10^k+1)\) has repeating
\(0^k9^k\); this is the clean companion to the
[998001 carry tower](decimal_998001_composable_carry_operator_and_proof_forge_20261209.md).
At \(B=10,k=3\) the positive denominator is 1001, while
\((10^3-1)^2=998001\) is on the negative-denominator side. More
generally for even \(B\), CRT splits \(B^{2k}-1\) into its two
coprime factors \(B^k-1,B^k+1\). The minus factor forgets the
half-turn (order \(k\)); the plus factor remembers it (order
\(2k\)). This is an exact two-sheet digit operation, not a
conjugacy of the decimal carry process with blue-line routing.

**A prime-local phase dictionary.** For base 2 every odd prime
dividing \(2^k+1\) sees a clock of order \(2^{v_2(k)+1}d\) with
\(d\mid k/2^{v_2(k)}\). By [Zsigmondy's theorem and its exception](rooted_moore_simplex_berggren_zsigmondy_27_20261208.md)
there is a prime with full order \(2k\) for all \(k\ge2\) except
\(k=3\). The exceptional size-six clock is faithful modulo 9,
but not modulo its only prime 3. At the six initial levels the
plus moduli and one faithful place are:

| order \(2k\) | blue loops | \(2^k+1\) | faithful modulus |
| ---: | ---: | ---: | ---: |
| 4 | 1 | 5 | 5 |
| 6 | 2 | 9 | 9 (not 3) |
| 8 | 4 | 17 | 17 |
| 10 | 24 | 33 | 11 |
| 12 | 88 | 65 | 13 |
| 14 | 288 | 129 | 43 |

For comparison, at order 18, the binary clock is faithful modulo
19, and \(8=2^3\) gives its signed six-phase subclock
\(8^3=-1\bmod19\). At order 20, \(2^{10}+1=25\cdot41\) is
faithful at **both** 25 and 41; reduction at 41 gives exactly the
[aliquot 20/41 order-20 comparison](aliquot_20_metagraph_10_radix9_64_first_return_20261209.md).
At order 24, \(4097=17\cdot241\) has periods 8 and 24 in its two
fields, so one loses the factor of three at 17 and can recover
it at 241. If \(k\) is a power of two, every prime divisor sees
full order, the [Fermat-clock](fermat_bott_doubling_gaussian_petersen_spin_20261209.md)
special case. The multiplicative clock preserves distance phase,
and not the independent mod-\(k\) terrace eligibility test. The
field mark and this combinatorial test are both needed.


The exact integral repair when projecting to a prime is also known.
For odd \(p\nmid B\), put \(r=\operatorname{ord}_p(B)\) and
\(e=v_p(B^r-1)\). Binomial lifting gives
\[
 \operatorname{ord}_{p^a}(B)=r\,p^{\max(0,a-e)} .
\]
Indeed raising \(1+p^e u\) to \(p\) increases its valuation above
1 by exactly one, while raising it to a \(p\)-unit leaves that
valuation unchanged. At size 6, \(8\equiv-1\pmod9\):
the full signed six-clock really does require the second
3-adic digit. At size 18 the reductions modulo \(3,9,27\) have
orders \(2,6,18\); the factor of nine invisible modulo 3 is
recovered through the actual \(3^3\) component of \(513\).
At size 20, the mod-5 order is just 4 but modulo 25 it is 20,
and the half-turn there is \(24=-1\bmod25\). So the recurring
8/9, \(3^3\), 24/25, and 41/42 labels touch genuine *level-sensitive*
clocks in this model, without identifying a modular clock with
Collatz, a square-sum path, or the prime-side RH filter.

## 5. Push the rigidity test to the next orders

Write the high semicircle of a loop in its \(\tau\) coordinates
as \(X=\{0,\ldots,k-1\}\); identify the other half by \(\rho\).
Every automorphism commuting with \(\rho\) is determined by
its permutation of \(X\). In fact that permutation must preserve
both the directed tournament \(T[X]\) and the symmetric
matrix \(C_{ij}=[i\to\rho j]\) including its diagonal;
conversely preserving both makes it such an automorphism.
The low half is the converse of the high half by \(\rho\),
and the symmetry of \(C\) follows by applying \(\rho\) to
the indicated comparison.

The finite test initializes colours by high-half outdegree
and the diagonal of \(C\), then refines each class by its
high-half outgoing and cross-half outgoing counts into all
current colour classes. Any remaining permutation preserves
each class. When all colour classes have size at most two
there can be no nontrivial tournament automorphism of odd
order acting inside those factors. If larger cells survive,
enumeration within them is an exact remaining test; no
such enumeration was needed in the completed ranges below.
This checks *centralizer* rigidity, not full automorphism
triviality and not injectivity of a scalar Hamilton height.

There is also an all-order obstruction to a large symmetry.
Let \(G\) be the commuting automorphism group on \(X\), and let
\(c\) be the \(k\)-cycle induced by \(\tau\) on the mirror pairs.
Every \(cg\), \(g\in G\), is a \(k\)-cycle by the inherited
transport theorem. For any element \(g\) of odd prime order
\(p\), erase its fixed points in the circular order of \(c\).
Two successive remaining sites cannot lie in the same
\(g\)-orbit. Otherwise a suitable power of \(g\) sends the
second site back to the first; the first-return map of that
\(cg^a\) on the support would then have a fixed point, whereas
a full \(k\)-cycle induces a full cycle on that support.
Thus every such \(g\) must move at least two interleaved
\(p\)-cycles. In particular \(G\) has no prime divisor larger
than \(k/2\). This prunes the unresolved all-order duplicate
question without assuming the full coset of cycles is by
itself enough to imply rigidity.

The completed certificate adds **658,560** loops at order 22 and **5,212,416** at order 24.
Its rows are:

| order | terraces | signed transports | blue loops |
| ---: | ---: | ---: | ---: |
| 20 | 6,068 | 194,176 | 97,088 |
| 22 | 41,160 | 1,317,120 | 658,560 |
| 24 | 162,888 | 10,424,832 | 5,212,416 |
| 26 | 1,656,792 | 106,034,688 | at most 53,017,344 |

All **10,424,832** lifts at order 24 are certified by stable
colour cells of size at most two; no unresolved transport
centralizers remain there. At order 26 the terrace/transport
count is exact but the line number is only an upper bound.




**Hamilton heights at the six initial levels.** Direct path DP on
the actual blue-loop endpoints, discarding the duplicate reading
from the other endpoint of a line, gives respectively
\(1,2,4,22,87,288\) distinct heights, not the line list.
At order 10, heights 15,257 and 15,393 each occur on two lines;
at order 12, height 524,153 does the same. At order 14 all 288
lines have different heights (range 24,292,961 to 24,855,901).
This is a finite statement about the loop subgraph, not a full
spectrum at those orders. Counting paths forgets a little of the
loop-arrangement data at 10 and 12 even when the exact future
transport is unique for each named presentation.

In the finite code the number of transports over an endpoint
is its commuting automorphism count. Its contribution to the
line count is thus \(1/(2|G|)\) per transport, not always \(1/2\)
in principle. Exact proof of zero duplicate transports at
all orders is open in this note. The code test is restricted
to the given blue-loop transport grammar, and the underlying
Chan–Pak spectrum remains open.

## Reproduction

Run the following with Node.js (use argument 12 for the complete order-24 check). The first argument is the last
half-order for the transport rigidity test (default 11). The
small finite endpoint heights 41 and 45 can also be read by
decoding the two \(k=3\) phases and applying the ordinary
subset/last-vertex path recurrence. The following finite scan
does not enumerate all tournaments. Add `--heights` for the
path totals through order 14 (with half-order cap at least 7).
The cited classification
reduces it to these terraces and lifts.

~~~js
function terraces(k, cb=null) {
 const N=(1<<k)-1, mid=k>>1, d=Array.from({length:k},(_,i)=>Array.from({length:k},(_,j)=>Math.min((i-j+k)%k,(j-i+k)%k))), a=[0], caps=Array(mid+1).fill(2);
 if(k%2===0)caps[mid]=1;
 let count=0,nodes=0;
 function dfs(mask,last) {
  nodes++;if(mask===N){count++;if(cb)cb(a);return;}
  for(let b=N^mask;b;b&=b-1){let bit=b&-b,j=31-Math.clz32(bit),x=d[last][j];if(!caps[x])continue;
  a.push(j);caps[x]--;dfs(mask|bit,j);caps[x]++;a.pop();
  }
 }
 dfs(1,0);return [k,count,nodes];
}

function lineStats(k, terraces, heights = false) {
  const n=2*k, N=(1<<k)-1, pc=new Uint8Array(1<<k);
  for(let j=1;j<=N;j++) pc[j]=pc[j>>1]+(j&1);
  const starts=new Int32Array(k+1), a=new Int32Array(k), b=new Int32Array(k);
  const colors=new Int32Array(k), out=new Int32Array(k);
  const sizes=new Int32Array(k), lists=new Int32Array(k);
  const init=new Int32Array(2*k), pair=new Int32Array(k*k);
  const freq=new Map(), full=(1<<n)-1;
  const dp=heights?new Int32Array((1<<n)*n):null, row=new Int32Array(n);
  let transports=0, unresolved=0, lines=0;
  const arc=(x,d)=>(x-starts[d]+n)%n<k;
  function height(){
    dp.fill(0);
    for(let i=0;i<k;i++){
      row[i]=a[i]|(b[i]<<k);
      row[i+k]=(N^b[i])|((N^a[i]^(1<<i))<<k);
    }
    for(let v=0;v<n;v++)dp[(1<<v)*n+v]=1;
    for(let s=1;s<full;s++)for(let z=s;z;z&=z-1){
      let v=31-Math.clz32(z&-z),h=dp[s*n+v];
      if(h)for(let zz=row[v]&~s;zz;zz&=zz-1){
        let q=zz&-zz;
        dp[(s|q)*n+31-Math.clz32(q)]+=h;
      }
    }
    let h=0;
    for(let i=0;i<n;i++)h+=dp[full*n+i];
    freq.set(h,(freq.get(h)||0)+1);
  }
  function numberCentralizers() {
    a.fill(0); b.fill(0); init.fill(0);
    for(let i=0;i<k;i++){
      if(arc(i,k)) b[i]|=1<<i;
      for(let j=i+1;j<k;j++){
        if(arc(i,j-i)) a[i]|=1<<j; else a[j]|=1<<i;
        if(!arc(j+k,k+i-j)){ b[i]|=1<<j; b[j]|=1<<i; }
      }
    }
    if(heights)height();
    let p=0;
    for(let i=0;i<k;i++){
      if(pc[a[i]]+pc[b[i]]!==k)throw Error('degree');
      let key=2*pc[a[i]]+((b[i]>>i)&1);
      if(!init[key])init[key]=++p;
      colors[i]=init[key]-1;
    }
    while(p<k){
      sizes.fill(0); lists.fill(0);
      for(let i=0;i<k;i++){let t=colors[i];sizes[t]++;lists[t]|=1<<i;}
      if(sizes.every(s=>s<=2)) return 1;
      for(let i=0;i<k;i++)for(let j=0;j<p;j++)
        pair[i*k+j]=pc[a[i]&lists[j]]*(k+1)+pc[b[i]&lists[j]];
      let q=0;
      for(let i=0;i<k;i++){
        let match=-1;
        for(let j=0;j<i;j++)if(colors[i]===colors[j]){
          let same=true;
          for(let v=0;v<p;v++)if(pair[i*k+v]!==pair[j*k+v]){same=false;break;}
          if(same){match=out[j];break;}
        }
        out[i]=match<0?q++:match;
      }
      if(q===p)break;
      p=q;colors.set(out);
    }
    if(p===k)return 1;
    unresolved++;
    const image=new Int32Array(k);
    function search(i,used){
      if(i===k)return 1;
      let ans=0;
      for(let j=0;j<k;j++)if(!(used>>j&1)&&colors[j]===colors[i]){
        let ok=true;
        for(let t=0;t<i;t++){
          let v=image[t];
          if((((a[i]>>t)^(a[j]>>v))&1) ||
             (((b[i]>>t)^(b[j]>>v))&1)){ok=false;break;}
        }
        if(ok){image[i]=j;ans+=search(i+1,used|1<<j);}
      }
      return ans;
    }
    return search(0,0);
  }
  const [,base]=terraces(k,list=>{
    function lift(i,x,used){
      if(i===k){
        starts[k]=x;
        const c=numberCentralizers();
        transports++;
        lines+=1/(2*c);
        return;
      }
      const r=(list[i]-list[i-1]+k)%k, d=k-r;
      if(!(used>>r&1)){starts[r]=x;lift(i+1,(x+r)%n,used|1<<r);}
      if(!(used>>d&1)){
        let y=(x-d+n)%n;
        starts[d]=(y+k)%n;lift(i+1,y,used|1<<d);
      }
    }
    lift(1,0,0);
  });
  const sorted=[...freq].sort((x,y)=>x[0]-y[0]);
  return {k,base,transports,lines,unresolved,distinctHeights:freq.size,
          repeated:sorted.filter(([h,c])=>c>2),min:sorted[0]?.[0],
          max:sorted.at(-1)?.[0]};
}

const cap = +(process.argv[2] || 11);
const giveHeights = process.argv.includes("--heights");
for (let k=2; k<=cap; k++) console.log(lineStats(k,terraces,giveHeights&&k<=7));
console.log("base-only checks", terraces(12), terraces(13));
~~~
