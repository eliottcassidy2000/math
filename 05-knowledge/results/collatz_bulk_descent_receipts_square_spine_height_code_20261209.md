# Collatz receipts that compose, strong tournament height codes, and an online square-sum spine

**PROVED:** a finite carry-envelope compiler which is complete for
same-odd-count comparisons on a bulk dyadic cylinder; a strong
tournament code with an injective *actual Hamilton count* and one arc
per bit; a prefix-preserving online square-sum embedding at
\(O_\epsilon(K^{4+\epsilon})\) label height. **FINITE-EXACT:** the
first comparison tables and an induced square-sum check through
80 shortcut starts. **OPEN:** universal Collatz descent and
cofinite Chan–Pak coverage.

Inherit the [labelled adaptive wedge](simplex_tournament_mod18_20261205/COLLATZ-ADAPTIVE-TOURNAMENT-WEDGE.md)
and [unlabelled SCC carry transducer](collatz_scc_tournament_rewrite_20261202/README.md),
which already encode parity words. The first needs the pinned frame;
the second can execute the arithmetic but its \(H=3^{s_2(n)}\)
forgets place values. Inherit also the [same-seed area test](collatz_same_seed_area_unit_contacts_20261209.md),
[joint word receipts](collatz_joint_viewpoint_tournament_receipts_20261209.md),
[and the 27 record atlas](micro_macro_descent_atlas_20261205/COLLATZ-27-RECORD-BASIS-AND-OFF-DIAGONAL-POWERS.md).
Here the extra carrier is a **minimal comparison table** and a
Hamilton-height code that retains the ordered digits. Sparse
relays transfer the same receipt to square-sum without pretending
that the two ambient graphs have the same edges.

## 1. Keep one best comparison, not all the trajectories

Use the shortcut \(T(x)=x/2\) when even,
\(T(x)=(3x+1)/2\) when odd. Halt at 1 in proof certificates.
A parity word \(w\) of length \(t\) with \(o\) odd bits has
\[
 T^t(x)=(3^o x+C_w)/2^t
\]
on its unique residue class modulo \(2^t\). This follows from
the usual [parity vector correspondence](https://websites.umich.edu/~lagarias/doc/bernstein.pdf);
the coefficient is obtained by repeated affine composition.
Use the **output carry** key
\[
       (o,c),\qquad c=2^{-t}C_w\bmod 3^o .
\]
This is a residue of the output, not \(C_w\bmod3^o\).
The factor of \(2^{-t}\) is indispensable when arrival times differ.
An integer \(z\) admits the inverse of a word with that key
exactly when \(z\equiv c\bmod3^o\); positivity of the resulting
source must still be checked. Indeed the inverse then yields
an integer \(y\), and \(3^o y+C_w=2^t z\) gives the unique
legal input parity class; the forward orbit agrees with the word.

**Finite compiler even with no time cutoff.** For a given odd
count cap \(O\), use the finite vertices \(0\le o\le O\),
\(c\bmod3^o\), with edges
\[
 \begin{aligned}
 0:\ &(o,c)\longmapsto(o,c/2),\\
 1:\ &(o,c)\longmapsto(o+1,(3c+1)/2).
 \end{aligned}
\]
Division is modular at the destination; multiplication by 3
makes the second rule well-defined from the previous modulus.
Breadth-first search from \((0,0)\) gives the shortest \(t_*\)
for every reachable key. At each shortest length carry the
largest integer \(C_*\) (and a realizing predecessor word).
All necessary predecessors are themselves shortest, because a
shorter predecessor in the same key would extend to a shorter
word to the target. At equal length, extension acts by
\(C\mapsto C\) or \(C\mapsto3C+2^t\), preserving order.
Hence one representative per reachable key is enough. The
space bound is \(\sum_{o=0}^O 3^o\) keys, not a claim of
efficiency as \(O\) grows. No external parity word archive
or arbitrary time bound is required for this closest comparison
of a prescribed key. This differs from the
[five-mirror simultaneous-length carry comparison](collatz_five_mirrors_20260929.md):
the clock permits unequal lengths, and the inverse thresholds
are enforced in the original seed.

**What the representative certifies.** Let \(x\) follow \(w\)
and put \(z=T^t(x)\). On the bulk \(x\ge2^t\), there exists
a smaller positive \(y\) arriving at \(z\) with the *same*
odd count and no more than \(t\) steps **iff**
\[
       t_*<t\quad\text{or}\quad (t_*=t,\ C_*>C_w).
\]
Use \(y=(2^{t_*}z-C_*)/3^o\). Every word \(v\) of nonzero
length \(l\) satisfies \(0\le C_v/3^o<2^{l-2}\) when \(o>0\):
its odd-position contributions are each at most
\(2^{l-1}3^{-j}\), for \(j=1,\ldots,o\).
The empty or all-even carry is zero. Since \(z\ge3^o\),
any compatible inverse in the stated range is positive.
For \(t_*<t\), the upper bound
\(y\le2^{t_*-t}(x+C_w/3^o)<x\) holds; for equal length
the sign is the difference of the two carries. The converse
follows by the minimal time and maximal final carry. At
\(x<2^t\) retain the **positivity test on the actual integer**;
a shortest competitor need not minimize a positive source
when some formal inverse sources are nonpositive. At a fixed
key and word, valid \(x\) are a cone cut by this affine
positivity test on the dyadic cylinder, not independent
modular samples.

An accepted receipt now stores just a smaller \(y\), the
two legal word addresses (or pointers into the table), and
their common landing \(z\). If \(y\) is certified to reach 1,
so is \(x\). This allows a strictly decreasing certificate
DAG: graph size allocates only the selected receipts, while
the shared tail downstream of a smaller seed is not
reproved in every packet. It also works alongside ordinary
first retreat, which uses \(C_w < x(2^t-3^o)\) in the same
affine frame. These are constructive implications, not a
compactness or uniform stopping theorem.

### A cylinder that does not retreat in the witnessed window

For \(j\ge0\), start with \(x=64j+15\). Its six parity bits in
chronological order are \(111100\). All six prefix slopes
are \(>1\), so its actual orbit has not passed below \(x\)
in the window. The table instead finds the five-step
\(11101\) comparison from \(y=32j+7\), with the same four odd
steps:
\[
 \frac{81(64j+15)+65}{64}
 =81j+20
 =\frac{81(32j+7)+73}{32},\qquad 0<y<x.
\]
Padding this competitor with an initial even step also gives
the equal-time comparison, from \(64j+14\). At level \(j=0\)
this is \(15\to7\) with common future 20; at \(j=1\) it is
\(79\to39\) with common future 101. The arrows here are
proof receipts, not single Collatz iterates. The effect is
to merge two smaller and larger histories where the direct
stopping-height test cannot yet fire.

**Finite exact census.** Enumerate all binary words of each
length, calling a word slope-surviving if \(3^{o_j}\ge2^j\)
at every prefix. There is no same-odd-count bulk comparison
for any of these words through depth 5. At depths 6, 12,
16, 18, the slope-surviving word counts are \(8,226,2114,7495\),
and the numbers with an available shorter arrival are
\(1,44,394,1391\). In this finite scan the *sets* with a
strict equal-time carry improvement agree with the shorter
sets through 18. No all-order equivalence is asserted.
The all-odd word \(1^t\) has no comparison in this same-count
menu at any cap \(t\): it is the unique word with \(o=t\)
at lengths \(\le t\). It is lawful on a cylinder of positive
integer starts for every fixed \(t\). This does not produce
a positive integer with an infinite all-odd word (the
dyadic address of that infinite word is \(-1\)). It states
precisely why excluding every growing **finite** cylinder is
not the correct necessary condition for a positive-seed proof.

## 2. An actual count that carries the bits, even after forgetting the labels

Take the [proved overlapping rail transfer](chanpak_overlapping_moore_cycle_rails_20261209.md)
with \(m\) consecutive reversed returns and nonempty middles.
Its Hamilton count is the product of \(F(M)=H(M)+A(M)\),
where \(A(M)=\sum_{S\subseteq M}H(M[S])H(M\setminus S)\)
counts ordered two-path splits. The mixed cycles are already
included in this product. In middle \(i=0,\ldots,m-1\)
put \(b_i=2i+4\) vertices in forward order. For digit zero
keep it transitive; for one reverse the first-to-third
comparison in that middle. The one bit creates an initial
directed triangle followed by transitive sites, and changes no
other comparison. Both states have the same middle order.
For the directed triangle \(H=3,A=12\), since the two empty
splits contribute 6 and the six nontrivial splits contribute
6. Ordinal padding multiplies \(A\) by 2 for each added
singleton, because its subset allocation is free. Therefore
\[
 F_{i,0}=1+2^{b_i},\qquad F_{i,1}=3(1+2^{b_i-1}),\qquad
 H(w)=\prod_i F_{i,w_i}.
\]
All boards are strong: the return rail and the long forward
arc link the rail sites (for one return the interior supplies
the forward path), and each middle lies between its two rail
sites. They all have the same untouched directed spine,
including all consecutive arcs inside the middles. Their
order is **exactly** \(m^2+4m+1\); independently toggling
any marked bit is one ordinary arc reversal.

**Macroscopic read, microscopic digits.** The ratio of the
two module heights is exactly
\[
 \frac{F_{i,1}}{F_{i,0}}=\frac32(1+\epsilon_i),
 \qquad \epsilon_i=\frac1{2^{b_i}+1}.
\]
So the real shortcut expansion \(3/2\) appears as the
main physical multiplier of an *individual graph flip*.
For the width-\(m\) code, divide \(H\) by the all-zero value.
It falls in the disjoint band
\[
 [(3/2)^s,\,(3/2)^s e^{1/12})
\]
for \(s=s_2(w)\), since \(\sum_{i\ge0}2^{-b_i}=1/12\).
One can also use exact rational interval comparisons by
using the product of all \(1+\epsilon_i\) as the upper
factor. Once \(s\) is read, divide by \((3/2)^s\).
The residual product can be decoded from the lowest
address \(i=0\) upwards: if the remaining factor is at
least \(1+\epsilon_i\), its next bit is 1; divide that
factor out. If the bit is zero, the entire tail product is
strictly smaller, since
\[
 \log(1+\epsilon_i)\ge\frac1{2^{b_i}+2}>
 \sum_{j>i}\log(1+\epsilon_j)
\]
(the right side is at most \(2^{-b_i}/3\)).
This is an exact count-only inverse at fixed width; no
arc labels, factorization or floating logarithms are needed
for this comparison-only decoder. The width is read from
order. Between widths the canonical heights also differ:
if the highest differing place is present in just one word,
its exponent \(b_i\) or \(b_i-1\) gives a primitive prime
divisor, since both exponents are at least 3 and the canonical
top bit is 1 with \(i\ge1\). More uniformly one can fix a
minimum width and use the strict dominance of baseline
products across successive widths:
\(H_{\min}(m+1)/H_{\max}(m)\ge F_{m,0}/[(3/2)^m e^{1/12}]>1\).
This comparison proves separation without needing a prime
exception at the initial odd exponent 3. It also shows that
the old SCC popcount loss is real if the smaller excess is
discarded.

For a shortcut output, first compute the digits with the
inherited arithmetic carry rule; translate by flipping exactly
the changed interior comparisons. A new top digit appends
one fresh rail cell, and dropping it deletes only that end
cell. On a fixed padded width the same literal arc edits
implement an arbitrary certified successor \(x\mapsto y\).
For instance the arithmetic receipt \(15\to7\), on width 4,
changes just the top bit; the actual heights are
\(1592020089\) and \(1060312275\), on the same 33 sites.
For \(79\to39\) use a common width 7 (78 sites); three
bit comparisons change. These are graph moves with visibly
different Hamilton counts, not an equality of the path count
with the arithmetic seed.

**Exact Chan–Pak consequence and limit.** Each integer has a
distinct witnessed odd height, and each prescribed digit update
has a physical realization. At width \(m\) this gives \(2^m\)
heights in one strong family. Nevertheless the entire family
over all widths contributes at most
\(\exp(O(\sqrt{\log X}))\) heights through \(X\), since the
baseline is at least \(2^{m^2+3m}\). Multiplicative address
selection is a sparse sub-spectrum, not \(H=n\) or coverage
of all large odd \(H\). The next target is a boundary move
that retains this inverse but changes the actual scalar
by a controlled additive remainder, as in the earlier
[23-anchored unit-offset fork](chanpak_single_arc_offset_fork_20261205/README.md);
the \(3/2\) factor alone cannot provide that.


### The exact spacing of the height code, and a reason not to use it as an energy

For \(m\ge2\), let \(B_m=\prod_{i<m}(1+2^{b_i})\) and
\(r_i=\frac32(1+\epsilon_i)\). The *least difference between any
two distinct heights* at width \(m\) is exactly
\[
 B_m(r_{m-2}-r_{m-1})
   = 9\,2^{b_{m-2}-1}B_{m-2}.
\]
It is attained by the two single-one words at the final
two sites; the gap is 72 already at width 2. For distinct
popcounts, the gap is bigger than
\(B_m(3/2-12/11)\), by the separation of the bands
and \(e^{1/12}<12/11\); this exceeds the displayed candidate,
which is \(<B_m(3/2)2^{-4}\).
At the same popcount let \(i\) be the first differing place;
then \(i\le m-2\). If \(i=m-2\), the last two digits must be
\(10\) versus \(01\), and the common earlier product can only
increase the gap. If \(i<m-2\), put \(x=2^{-b_i}\).
After removing the common factors and the \(3/2\) powers,
the gap is at least
\[
 (1+\epsilon_i)-\prod_{j>i}(1+\epsilon_j)
 \ \ge\ \frac{16}{17}x-\frac{x}{3-x}\ >\ x/2.
\]
Here \(x\le1/16\), the product is bounded by \(e^{x/3}\), and
\(e^u-1\le u/(1-u)\) for \(0\le u<1\).
But \(x\ge4\cdot2^{-b_{m-2}}\); even before reinstating the
\(3/2\) powers this gap beats the last-two candidate.
Thus not even many coordinated bit flips can give a unit
gap in this fixed-width register. A second additive channel
would really have to enlarge it, not just choose smarter
digits.

The injective Hamilton height is an **address**, not a
decreasing Collatz energy: on any common width,
\(H(2^{j-1})>H(2^j)\) although the arithmetic even step
\(2^j\to2^{j-1}\) lowers the seed. Both have a single one
and \(r_{j-1}>r_j\). Keeping the decoded comparison
\(y<x\) in the receipt is therefore essential. The count
stores the address reversibly without substituting for the
order relation used to certify the descent.

## 3. Square-sum microcosm: protect a route without rebuilding the board

The archived [mod-seven construction](induced_square_forests_subdivisions_20261019/SUBDIVISION_MOD7_CONSTRUCTION.md)
already embeds any *finished finite* graph's exact two-subdivision
induced at \(O(K^4)\), using a single parameter block sized for
the whole graph. Use its two-vertex bridge, but change the
selection so it works **online with no label changes**, even
when future endpoints are not known. This is different from the
[scale-nine compatible prefix glues](square_sum_nine_gluing_20261209/README.md)
or the [8–9 golden reuse of a given path](square15_golden_seams_zeckendorf_three_bit_selector_20261209.md):
we are growing a sparse protected set, not new contiguous
Hamiltonian paths.

At event \(t\) either allocate one new base vertex, or add one
edge between two already allocated distinct base vertices.
Every new edge will have two private interior labels; its
original endpoints never need to be relabelled. The base labels
remain independent in the ambient square-sum graph.

* To allocate a base label, choose \(a\in[1,64t^2]\) distinct
  from the old labels and whose sum with each is nonsquare.
  The old set has at most \(2t\) sites; each excludes at most
  \(\sqrt{64t^2}+2\) candidates (unit square spacing count
  in a translated interval, plus the label itself).
* To add an edge \(a\to b\), choose \(v\) of the parity
  required for \(u=(v^2-a-b-1)/2\) to be integral, and put
  \[
            U=u^2-a,\qquad V=v^2-b.
  \]
  The route is \(a\!-\!U\!-\!V\!-\!b\), with squares
  \(u^2,(u+1)^2,v^2\). At \(v\ge20t\), all new labels
  are positive and \(U>V\). Thus the large-to-small interior
  route also encodes the declared direction, once base roles
  are supplied. This allows two separately designated
  oriented edges between a pair if needed.
* To prevent any extra edge to an old label \(z\ne a\) from
  \(U\), exclude the finitely many solutions of
  \(s^2-u^2=z-a\): they are bounded in number by twice the
  divisor count of \(|z-a|\). The same argument excludes
  extraneous \(V\)-edges via \(s^2-v^2=z-b\), and collisions
  of vertices exclude at most two positions per old label.
  Since \(u\) grows injectively with \(v\), no multiplicity
  is lost in this bound. The route is thus exactly the only
  new induced adjacency to the old graph.

If \(M\) is the largest old label, \(\tau(d)\ll_\theta d^\theta\)
for every fixed \(\theta>0\) gives a legal \(v\ll_\theta t M^\theta\)
and new labels \(\ll_\theta t^4 M^{4\theta}\).
For any \(\epsilon>0\), choose
\(4\theta(4+\epsilon)<\epsilon\); a sufficiently large constant
in \(M_t\le C_\epsilon t^{4+\epsilon}\) then closes by induction.
The divisor bound is effective: for primes
\(p\ge2^{1/\theta}\) the factor \(e+1\) is bounded by
\(2^e\le p^{\theta e}\); the finitely many small primes
supply a product of bounded ratios.
This gives **one infinite compatible construction**, not a
family of finite embeddings which may disagree on overlaps.
Its event bound applies without uniformity assumptions on
which edges arrive or how far their designated integer
names are from their allocated square-sum labels.

For the actual Collatz graph, reveal the edge for each \(n\ge2\)
in order, allocating its shortcut target when first needed;
the event count is \(O(n)\) after processing integers
through \(n\). Mark \(1\) terminal. One can also reveal *only*
the receipt graph or append a checked merge edge to the
physical shortcut edges, keeping the two edge sorts distinct.
For the rail code above take the spine labels in order from
an online square-sum path built this way; all bit changes leave
every protected spine arc intact, and earlier assignments
survive appending whole cells. Alternatively at a selected
fixed \(m\ge4\) (board size at least 33) use a square-sum
Hamiltonian path on the consecutive prefix of the appropriate
size, by [the established eventual square-sum construction](https://arxiv.org/abs/2002.03705).
That option gives a large-size consecutive channel for every
bit at once; it does **not** assert nested consecutive labels
between orders. The sparse online channel provides the nesting.

The local checks are real square-sum edges and actual tournament
routes. A labelled equivalence of graphs is not asserted:
the square-sum carrier realizes the designated subdivided edges,
the tournament carrier completes comparisons and encodes digits by
\(H\), and the arithmetic correctness still comes from the affine
comparison on the same integer. A polynomial geometric label bound
cannot force a Collatz orbit to enter the finite core.

## 4. Exact replay

The carry scan below enumerates through 18 all words and all
bulk signature collisions as specified, counting equal-time and
shorter ones separately. For the geometric control, allocate the
least usable labels, process all shortcut edges through 80,
then append the certified \(15\to7\) comparison. This gives
93 base labels, 253 total sites, 240 induced edges, and maximum
label 13,608,168. The extra three-edge route is
\(57-1040343-2098-18\). The leading 57 and final 18 are
the allocated square-sum labels of 15 and 7, not the arithmetic
seeds themselves. The finite replay verifies all unordered
pairs, not only the selected sums. JavaScript exact integer
arithmetic here stays below \(2^{53}\) for these sizes; the
proof itself uses arbitrary integers.

~~~js
function scan(cap,seeds){
 const p3=Array.from({length:cap+1},(_,i)=>3**i), p2=p3.map((_,i)=>2**i);
 const D=new Map(), results={};let row=[[0,0,0,0,0,1]]; // o,B,residue,output,word,safe
 const picked=seeds.map(x=>[x,x,0,0]);
 D.set("0:0",[[0,0,0]]);
 const stats=[];
 for(let t=1;t<=cap;t++){
   let next=[], best=new Map(), v=Math.pow(2,t-1), target= new Map(), want=new Map();
   for(const p of picked){
     let [x,z,k,w]=p, b=z&1;
     p[1]=(b?3*z+1:z)/2; p[2]=k+b; p[3]=w+b*v;
     let id=p[2]+":"+p[1]%p3[p[2]];
     if(!results[x]){let l=target.get(id)??[];l.push(p);target.set(id,l);}
   }
   for(const [o,B,r,y,w,s] of row)for(let b=0;b<2;b++){
     const j=b^(y&1), B1=(b?3:1)*B+b*v, o1=o+b, z=y+j*p3[o];
     let y1=(b?3*z+1:z)/2, w1=w+b*v, q=[o1,B1,r+j*v,y1,w1,s&&p3[o1]>=2*v];
     next.push(q);const id=o1+":"+y1%p3[o1];
     if(!best.has(id)||best.get(id)[1]<B1)best.set(id,q);
     if(target.has(id)){let l=want.get(id)??[];l.push([t,B1,w1]);want.set(id,l);}
   }
   let safe=0,equal=0,short=0,unch=0;
   for(const q of next)if(q[5]){
    const id=q[0]+":"+q[3]%p3[q[0]];safe++;
    const a=best.get(id)[1]>q[1], b=D.has(id);equal+=a;short+=b;unch+=a!==b;
   }
   for(const [id, ps] of target)for(const [x,z,k,w] of ps){
     let bestm=null;
     for(const [l,C,v] of [...(D.get(id)??[]),...(want.get(id)??[])]){
       let y=(p2[l]*z-C)/p3[k];
       if(Number.isInteger(y) && y>0 && y<x && (!bestm||y<bestm[0]))bestm=[y,l,v,k,w,z,t];
     }
     if(bestm)results[x]=bestm;
   }
   for(const [id,q] of best){if(!D.has(id))D.set(id,[[t,q[1],q[4]]]);}
   row=next;stats.push([t,safe,equal,short,unch]);
 }
 return {stats,results};
}
function squareReceipts(N) {
 const bases=new Map(), used=[], expected=[], relays=[];
 function square(s){const r=Math.floor(Math.sqrt(s));return r*r===s;}
 function base(n){if(bases.has(n))return bases.get(n);let a=1;
   while(used.some(z=>z===a||square(z+a)))a++;
   used.push(a);bases.set(n,a);return a;
 }
 function relay(n,m) {
   let a=base(n),b=base(m),v=1;if(v%2!==(a+b+1)%2)v++;
   for(; ;v+=2){let u=(v*v-a-b-1)/2,U=u*u-a,V=v*v-b;
     if(u<=0||U<=V||V<=0||used.includes(U)||used.includes(V))continue;
     if(used.some(w=> (w!==a&&square(U+w))||(w!==b&&square(V+w))))continue;
     if(!square(a+U)||!square(U+V)||!square(V+b))throw Error('relay');
     used.push(U,V);relays.push([n,m,a,U,V,b]);
     expected.push([a,U],[U,V],[V,b]);return;
   }
 }
 base(1);for(let n=2;n<=N;n++)relay(n,n%2?(3*n+1)/2:n/2);
 relay(15,7);
 const edges=new Set(expected.map(([a,b])=>[Math.min(a,b),Math.max(a,b)].join()));
 for(let i=0;i<used.length;i++)for(let j=0;j<i;j++) {
  const x=used[i],y=used[j],type=edges.has([Math.min(x,y),Math.max(x,y)].join());
  if(type!==square(x+y))throw Error('induced');
 }
 return {bases:bases.size,vertexCount:used.length,edges:edges.size,max:Math.max(...used),kept:relays.filter(([n])=>[2,3,7,15,27,79].includes(n))};
}
console.log(scan(18,[7,15,27,79,703]));
console.log(squareReceipts(80));
~~~
