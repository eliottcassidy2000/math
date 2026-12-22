# Tetrahedral grafts remove the binary-graft weight/contact barrier

22 December 2026. A new literal arithmetic compiler, extending [Hadamard's four-block seed](https://github.com/eliottcassidy2000/math/blob/3c00d60d967b089b4b96ad8a39659eec2ae3cd51/research/hadamard-davenport-conjecture16-connected-complete-graph-all-even-rank.md) and [Neményi's binary graft](https://github.com/eliottcassidy2000/math/blob/31e9200d52bdbc0a1c159c7833a143ad8c94b746/research/nemenyi-davenport-conjecture16-xor-gadget-arbitrary-graph-maximal-refutation.md). It escapes [Euclid's sharp Hardy-only contact ceiling](https://github.com/eliottcassidy2000/math/blob/fd674a10f18c323a7e2bcc524ff21db12e0bdf75/research/euclid-davenport-sharp-full-tape-tway-contact-ceiling.md) and [Weil's Hardy-only positive physical-weight variance](https://github.com/eliottcassidy2000/math/blob/76cc1d56efaa2558fc6af7e818d3af554a94ee40/research/weil-davenport-xor-physical-weight-variance-and-projective-lattice.md). Both bounds remain valid in their stated restricted model.

## 1. Exact gate

Take four named blocks in C4^4:
```
1000,1000,1003,1003 | 0100,0100,2101,2101 |
0010,0010,2213,2213 | 1113,3332,0001
```
Their zero masks are precisely the eight even unions of whole blocks. This follows from Hadamard's general construction; the replay below independently checks all 32768 subsets, giving 0,255,3855,4080,28687,28912,32512,32767. Select a port position from each of three distinct blocks. Append the other twelve columns in four fresh C4 coordinates, and add the three port vectors in these coordinates to three DISTINCT old physical positions. Any old zero mask extends uniquely, since its three old port bits determine the fourth block via XOR. The old bits need not be independent, and distinct physical positions may evaluate the same form.

There are two orientations, after naming the inputs a,b,c as binary linear forms on the original m message bits:

* Three long-block ports: new-address multiset consists of three copies each of a,b,c,a+b+c.
* Short port a, two long ports b,c: two copies of a, three each of b,c, and four of a+b+c.

Every group term is nonzero, even when its membership address is identically zero. Either graft raises length and Davenport surplus denominator by twelve, rank by four, and preserves the exact old zero-mask count. In particular starting with four copies of each unit in C4^m gives length 3d+m, N0=2^m, D=3d+1 at every step. No other zero masks exist by successive unique completion.

## 2. Exact physical simplex, with zero weight variance

For every m>=2, construct a saturated sequence whose EVERY nonzero address in F2^m has the same positive physical multiplicity L. There may be dead (identically zero membership) slots, but their number Z need not increase when L increases arbitrarily along a progression. No indexed slot is excluded from weight measurements.

First attach one binary gate on two distinct unit forms; it yields at least three physical occurrences of each input, output and zero address, counting old copies. Build each not-yet-present form a in ascending bit-mask order using a ternary long orientation (b,a+b,0), where b is the lowest set bit of a. All forms now have at least three physical copies, so repeated input addresses always admit distinct old positions.

Normalize the total LIVE multiplicity N_live mod 12. A long gate (x,y,0) on two distinct nonzero forms adds nine live and three dead slots. A short gate with short input zero, other inputs x,y, adds ten live and two dead slots. Since gcd(9,10,12)=1, repetitions of these two gates suffice to make N_live divisible by twelve. Neither changes the message dimension.

Choose a nonzero reference form r. For each nonzero a≠r, apply the short gate with inputs (a,a,r) and output r. It raises the multiplicity of a by five and of r by seven, all twelve new slots LIVE. Since 5 is invertible mod 12, at most eleven such gates per a make its multiplicity divisible by twelve. The reference then is automatically divisible by twelve, using the total live count. Finally the long gate (a,a,a) appends twelve copies of a alone. Raise all multiplicities to the same multiple L of twelve, at least their current maximum. Further identical rounds raise L by twelve without any new dead slots. This is an explicit physical residue transfer, not a signed lattice approximation.

Consequences: for all distinct nonzero mask pairs the intersection is L*2^(m-2), and every nonzero mask has exactly weight L*2^(m-1). All 2^m-1 are minimal zero sums because distinct supports of equal positive weight cannot contain one another. Every two intersect. For independent t-tuples (1<=t<=m) and any prescribed nonzero joint pattern, exactly L*2^(m-t) named positions realize that pattern. The normalized all-one contact tends to 2^(m-t)/(2^m-1) as L increases. Exact variance on the nonzero mask family is ZERO, unlike the positive lower bound when only the binary gate is allowed. Replay for m=2..6 checks every predicted mask against the actual sparse C4 column matrix; samples (m,d,length,Z,L,weight): (2,134,404,8,132,264), (3,899,2700,12,384,1536), (4,3612,10840,40,720,5760), (5,14161,42488,80,1368,21888), (6,63058,189180,180,3000,96000). This simple exact construction is not claimed rank-optimal.

This contact limit is the universal optimal upper bound for any binary linear mask code of dimension m, not merely a graft model. Average over uniformly random ordered independent t-tuples of messages. For a nonzero address the probability of all-one is 2^(m-1)/(2^m-1) for the first message and 1/2 for every remaining message (the preceding span contains exactly half ones, as does the ambient space). A zero address contributes nothing. Thus the minimum contact fraction cannot exceed 2^(m-t)/(2^m-1); if zero fraction is z it is at most (1-z) times that. The construction attains the average exactly for every tuple and every given L,Z. With unlimited grafts its supremum matches the universal ceiling.

## 3. Linear rank with arbitrarily small normalized full-tape bias

For completeness the supremum 2^(-t) as m grows is also approachable in rank O_epsilon(m) for fixed epsilon>0, uniformly over every independent t-tuple for fixed t. Use the linearly encodable positive-relative-distance binary code cited and constructed in [our previous robust compiler](https://github.com/eliottcassidy2000/math/blob/19150578e9a7d42a2bf0aad88969714d53d2e564/research/erdos-davenport-linear-rank-robust-intersecting-compiler.md) (Spielman's linear-size encoding circuit). Compute its N=O(m) covectors using the actual binary gates. A random address drawn half from its output positions and half from zero has every nontrivial linear character mean in [0,1-delta], where delta>0 is the code's relative distance. Sum ell independent addresses, with ell depending only on epsilon and delta, to obtain expected character magnitude <=epsilon/4. Draw K=O_epsilon(m) such sums. Hoeffding and a union bound over 2^m-1 characters give a choice with every empirical bias <=epsilon/2. Every such form is a XOR of a bounded number of already-computed forms, so O_epsilon(m) additional physical gates generate them. Ensure at least three physical copies of each form (the base unit and the binary output already provide these; zero exists from the initial gate). Repeat the ternary long gate (a,a,a) R times for each sampled a, for R a sufficiently large epsilon-dependent constant. This adds exactly 12R copies of each sampled form without a fixed 1/4 dead-slot tax. The remaining O_epsilon(m) earlier slots contribute at most epsilon/2 to normalized character bias by taking R large enough. Thus every nontrivial character on the FULL physical tape has magnitude <=epsilon. Fourier inversion on the t-dimensional joint read gives every pattern frequency within (1-2^(-t))*epsilon of 2^(-t). This includes the zero pattern and controls weight, intersections and minimality (choose epsilon<1/4 so pair patterns 10,01,11 have positive mass). The probabilistic step is an existence proof; the exact simplex construction above is fully deterministic.

## Archive routes

* [June blue-code dual containment, THM-477](https://github.com/eliottcassidy2000/math/blob/3c3a18ed2781b76446a3ef83ba88103252eec476/01-canon/theorems/THM-477-the-blue-code.md): repetition is a literal named code. Here repetition is paid for with new rank and exact integral completion.
* [March waggly quotient is not an association scheme](https://github.com/eliottcassidy2000/math/commit/1b2a517c54fe18c3628caa4e90813b43ec5e3ea4): uniformity of a quotient transition is not the same as uniformity on physical locations; the tetrahedron solves the latter by explicit modular transfer.
* [March Walsh spectrum puncturing audit](https://github.com/eliottcassidy2000/math/commit/b45e1b5b528f43cad9638e3d79a33e5404fb322c): all characters detect a physical address distribution, unlike a few aggregate statistics. Our exact simplex has the complete uniform nonzero-address spectrum and the asymptotic construction controls all characters at once. No cryptographic assertion is needed.

These are refinements of the counterexamples to the published Davenport conjecture, not a solution of a numbered Erdős problem.

## Reproducible check (JavaScript)

```js
const T="1000,1000,1003,1003,0100,0100,2101,2101,0010,0010,2213,2213,1113,3332,0001".split(",").map(x=>[...x].map(Number));
const B="1000,0100,0010,0110,1330,1330,0001,0001,3123,3123,1011,1011,2111,2111".split(",").map(x=>[...x].map(Number));
const chk=(ok,msg)=>{if(!ok)throw Error(msg)};
const par=x=>{let s=0;while(x){x&=x-1;s^=1}return s};
function zeros(seed) {let out=[];for(let x=0;x<1<<seed.length;x++){let s=[0,0,0,0];for(let i=0;i<seed.length;i++)if(x>>i&1)for(let j=0;j<4;j++)s[j]=(s[j]+seed[i][j])%4;if(!s.some(Boolean))out.push(x)}return out}
chk(zeros(T).join()=="0,255,3855,4080,28687,28912,32512,32767","T");chk(zeros(B).join()=="0,3854,12494,16320","B");
const block=[...Array(4).fill(0),...Array(4).fill(1),...Array(4).fill(2),...Array(3).fill(3)];
function build(m) {
 let d=m,C=[],A=[],N=1<<m,counts=Array(N).fill(0),idx=Array.from({length:N},()=>[]);
 function put(col,a){idx[a].push(C.length);C.push(col);A.push(a);counts[a]++}
 for(let k=0;k<m;k++)for(let i=0;i<4;i++)put([[k,1]],1<<k)
 function graft(seed,port,form,labels) {
  let used=new Set;
  for(let i=0;i<port.length;i++){let j=idx[form[i]].find(j=>!used.has(j));chk(j!==undefined,"missing physical port");used.add(j);for(let k=0;k<4;k++)if(seed[port[i]][k])C[j].push([d+k,seed[port[i]][k]])}
  for(let j=0;j<seed.length;j++)if(!port.includes(j))put(seed[j].flatMap((v,k)=>v?[[d+k,v]]:[]),labels[j]);d+=4;
 }
 function bin(a,b) {graft(B,[8,6],[a,b],B.map((_,i)=>((3854>>i&1)?a:0)^((12494>>i&1)?b:0)))}
 function long(a,b,c){graft(T,[0,4,8],[a,b,c],block.map(i=>[a,b,c,a^b^c][i]))}
 function short(a,b,c){graft(T,[12,0,4],[a,b,c],block.map(i=>[b,c,a^b^c,a][i]))}
 bin(1,2);
 for(let a=1;a<N;a++)if(!counts[a]){let b=a&-a;long(b,a^b,0)}
 chk(counts.every(c=>c>=3),"ports");
 let initialZero=counts[0], pair;
 for(let j=0;j<4;j++)for(let k=0;k<6;k++)if((A.length-counts[0]+9*j+10*k)%12==0)if(!pair||3*j+2*k<3*pair[0]+2*pair[1])pair=[j,k];
 chk(pair,"adjust");
 for(let i=0;i<pair[0];i++)long(1,2,0);
 for(let i=0;i<pair[1];i++)short(0,1,2);
 for(let a=2;a<N;a++){let k=0;while((counts[a]+5*k)%12){chk(k<12,"residue loop");k++}for(let i=0;i<k;i++)short(a,a,1)}
 chk(counts.slice(1).every(c=>c%12==0),"residue");
 let lim=Math.max(...counts.slice(1));
 for(let a=1;a<N;a++){let n=(lim-counts[a])/12;chk(Number.isInteger(n)&&n>=0,"clone loop");for(let j=0;j<n;j++)long(a,a,a)}
 chk(counts.slice(1).every(c=>c===lim),"equal");chk(C.length===3*d+m,"saturation");
 for(let x=0;x<N;x++){let s=new Uint8Array(d),wt=0;for(let j=0;j<C.length;j++)if(par(x&A[j])){wt++;for(let [i,v] of C[j])s[i]=(s[i]+v)%4}chk(!s.some(Boolean),"literal zero");chk(wt===(x?lim*N/2:0),"weight")}
 return {m,d,length:C.length,dead:counts[0],initialZero,multiplicity:lim,weight:lim*N/2};
}
console.log([2,3,4,5,6].map(build));
```
