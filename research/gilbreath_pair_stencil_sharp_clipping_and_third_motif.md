# Pair-stencil rigidity from the odd window and a third-motif exception

[Two-distance clipping and optimum](https://github.com/eliottcassidy2000/math/commit/e5d1352e3c250a1c0874017bb132250b9710c356) · [Archive: integer-mark multicover](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/two-contact-inverse-motif-covering-and-pair-repair.md) · [Carraher–Galvin–Hartke–Radcliffe–Stolee: distance graphs](https://arxiv.org/abs/1401.7183).

## The sharp clipping bill

Consider a periodic integer schedule x satisfying x_i+x_(i+d)≥2q+1 for each allowed distance d. Even signed x are allowed for the lower bounds. Let z be x clipped to [q,q+1]. If the distance graph contains an odd cycle of length L=2k+1, then
```
mean |x−z| ≤ L (mean x−mean z).
```
Indeed, let S_t={i:x_i≤q−t}, U_t={i:x_i≥q+1+t} for t≥1. Every graph neighbor of S_t belongs to U_t, and S_t is independent. On each translate of the odd cycle, a nonempty independent subset of size j≤k has at least j+1 distinct cycle neighbors: the two shifted copies by ±1 in cycle order both have size j and cannot coincide, since shift by 2 is transitive on an odd cycle. Count translates over a full period, counting cycle positions even if a short period identifies their labels. This gives |U_t|≥(1+1/k)|S_t| per period. With A=Σ_t|S_t| and B=Σ_t|U_t|, the desired inequality is A+B≤(2k+1)(B−A).

For two distances a,b, put g=gcd(a,b), L=(a+b)/g. Assume L odd. On a normalized residue lane every window of length L is an L-cycle by stepping a/g modulo L. The bound is sharp: assign q−t to a periodic maximum independent set on every lane and q+1+t to its complement. For nonnegative x use 1≤t≤q. The pair optimum is μ=q+(k+1)/L; it follows that every exact periodic optimizer is already clipped.

## Positional rigidity; not just the optimum density

In each lane let y_i=1 when z_i=q and 0 otherwise, and put D_i=k−Σ_(0≤j<L)y_(i+j). All D_i≥0, their mean over lanes is L(mean z−μ), and D_(i+1)−D_i=y_i−y_(i+L). A run of tight windows follows one modular maximum-independent-set phase throughout its union; the next bit is forced whenever both successive windows are tight. In a whole period the fraction of starts of nontight windows is at most L(mean z−μ), and the fraction of positions disagreeing with their shift by gL is at most twice this bound. Combining the cost identity with clipping, if E=mean x−μ then
```
mean |x−z| + fraction of nontight starts ≤ L E.
```
At E=0 each lane has exactly one of L phases: on the odd cycle, k selected vertices leave one consecutive pair of unselected vertices and otherwise alternate. Thus there are exactly L^g bi-infinite periodic optimizers with phases named by the original integer labels. This is a local defect estimate, not global Hamming proximity to a single phase.

## Exact price of a large motif that disappears after the first uniform layer

If all larger motifs have at least three points, they are automatically covered by the clipped pair optimizer for odd demand 2q+1 with q≥1 since every point has weight at least q. For even demand 2q the constant q works. Demand 1 can be different even if the two pair motifs share no common unit-circle zero.

Use pair distances 1,2 and add C_s={0,3,…,3(s−1)} with s≥3. At demand 1 cap all nonnegative marks at 1. The unmarked sites have successive gaps at least 3. They cannot have s−1 consecutive gaps equal to 3, exactly the event forbidden by C_s. If there are M gaps in a cyclic period and R of them are at least 4, then M≤(s−1)R and period length ≥3M+R. Equality is attained by repeating s−2 gaps of 3 and one gap of 4; no other 3-progression on the unmarked sites can skip a gap. The exact raw coverage density at demand 1 is therefore (2s−1)/(3s−2), surcharge 1/[3(3s−2)] over the pair value 2/3. At every larger demand the added stencil costs zero. This concerns periodic shared raw sampling, not pair-query complexity or prime gaps.

## Replay

Node.js, 16,222 signed periodic checks of the joint defect formula, plus 8,095 admissible binary checks of the third-stencil bound.
```js
let ncheck=0;
for (const [a,b,L] of [[1,2,3],[1,4,5],[2,3,5],[2,5,7]]) {
 for(let N=1;N<=8;N++) for(let w=0;w<4**N;w++) {
   const x=Array.from({length:N},(_,i)=>((w>>>(2*i))&3)-1);
   if(x.some((z,i)=>z+x[(i+a)%N]<1||z+x[(i+b)%N]<1))continue;
   const z=x.map(v=>Math.max(0,Math.min(1,v)));
   const sum=u=>u.reduce((s,v)=>s+v,0);
   const clip=sum(x.map((v,i)=>Math.abs(v-z[i])));
   const loss=sum(x)-sum(z), delta=L*sum(x)-N*(L+1)/2;
   const d=z.map((_,i)=>(L-1)/2-Array.from({length:L},(_,j)=>1-z[(i+j)%N]).reduce((s,v)=>s+v,0));
   if(clip>L*loss||d.some(v=>v<0)||sum(d)+L*loss!==delta||
      d.some((v,i)=>d[(i+1)%N]-v!==z[(i+L)%N]-z[i]))throw Error('odd cycle');
   ncheck++;
 }
}
let bcheck=0;
for(let s=3;s<=8;s++)for(let N=1;N<=16;N++)for(let mask=0;mask<2**N;mask++){
 const y=i=>(mask>>>(i%N))&1; let c=0,good=true;
 for(let i=0;i<N;i++)if(y(i)){
  c++;
  if(y(i+1)||y(i+2)||Array.from({length:s},(_,j)=>y(i+3*j)).every(Boolean)){good=false;break;}
 }
 if(!good)continue;
 if(c*(3*s-2)>N*(s-1))throw Error('extra stencil');
 bcheck++;
}
console.log(ncheck,bcheck);
```
