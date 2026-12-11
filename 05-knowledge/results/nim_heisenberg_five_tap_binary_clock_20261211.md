# A five-tap tournament clock with three vertex reads over F2

The [finite-field primary-bin law](./hadamard_nim_finite_field_primary_bin_observer_budget_20261211.md) lets a reversible equivariant update choose arbitrary time polynomials. Here the same arithmetic appears in a fixed spatial stencil: on the lexicographic Heisenberg Cayley tournament, **five outgoing XOR taps suffice, and are necessary, to recover 27 independent binary words from three fixed vertices in nine reads**. This beats the four simultaneous observers needed when [all outgoing arcs are used as taps](./nim_heisenberg_native_adjacency_observer_census_20261211.md). There is no freely chosen off-tournament edge or read linear combination in the construction.

## Clock and exact readout

Work in the Heisenberg group H = F3³, with (x,y,z)(a,b,c) = (x+a,y+b,z+c+xb). Fix the skew connection set whose first nonzero entry is 1. The five taps are

    B = {(1,0,0), (1,0,1), (1,1,0), (1,1,1), (1,2,0)}.

Set (Au)(g) = XOR over h in B of u(gh). Every tap advances the first coordinate by 1. Read just (0,0,0), (0,1,0), (0,2,0), at times 0 through 8. The bit-mask certificates below give rank 3j after j=1,…,9 rounds, so the full 27-by-27 observation matrix is invertible over F2 and stays invertible over any characteristic-two field of words. Nine rounds are optimal by dimension. Three observers are optimal even with arbitrary field-linear reads and arbitrary H-equivariant updates: over a splitting field, the multiplicity-side action of such an update in either three-dimensional irrep is repeated across three copies. Scalar extension cannot change observation ranks.

The finite-field decomposition explains why this tiny stencil works. For one character from each of the four conjugate pairs, in the order (1,0), (1,1), (1,2), (0,1), the eigenvalues are ω,1,ω²,ω², where ω²+ω+1=0. Together with the trivial character and the conjugate partners, this puts three chains each in the X+1 and X²+X+1 bins. In the dimension-three sector over F4, the usual Weyl matrices P e_j=e_(j−1), Q e_j=ω^j e_j give the multiplier ∑ ω^z Q^y P^x as

    [0 1 0; 0 0 1; ω² 0 0].

Its cube is ω²I, and its conjugate cubed is ωI. The common base-field bin is X⁶+X³+1: its roots have order 9, so the least exponent j such that 2^j≡1 mod 9 is 6, giving irreducibility over F2. It occurs in three copies. The three bins have dimensions 3,6,18. The one-, two-, and six-step primary budgets thus add to nine; the explicit readout attains this budget using actual vertices. The clock itself has exact order nine.

## Why fewer reversible taps cannot work

This lower bound even allows any distinct group elements as taps, including identity. An even number of taps kills the constant vector. One tap is a permutation of order dividing three, since every element of H cubes to identity. Its full history only repeats the first three rounds, not enough with three reads.

With three taps, project their support to H/Z(H)=F3². If the three projections are distinct, there is a nonzero linear functional taking different values on all three: choose its kernel line outside the at most three pair-difference directions (there are four lines). Its order-three character evaluates the three taps to 1,ω,ω² in some order, giving eigenvalue zero. If the projections are all equal, the three central coordinates exhaust F3, and the multiplier vanishes in a degree-three representation with nontrivial central character. If exactly two projections agree, two scalar multiples of one Weyl matrix add to a nonzero scalar multiple of it. Factor it out: the remaining factor has form I+cW, where c in F4 is nonzero and W represents a noncentral element. W has all three cube roots as eigenvalues. Indeed if its x-coordinate is nonzero the shift cycles the three coordinate lines and W³=I; otherwise its y-coordinate is nonzero and the three distinct diagonal entries give the result. Thus I+cW is singular. The three cases exclude *every* reversible three-tap mask, independent of the lex orientation.

The extra enumeration verifies that of the 1,287 five-tap submasks of this orientation, 441 are invertible and 54 attain the joint optimum with three coordinate reads in nine rounds. Fixing one read at identity in that search loses no cases: left translation commutes with the clock. These are counts of fixed stencils, not tournament isomorphism classes. This is an additive reversible cellular automaton, not a statement about nonlinear Rule 30 dynamics or the Sprague–Grundy value of an adjacency board.

## Exact replay

```js
const result=(function(){
const V=Array.from({length:27},(_,i)=>[(i/9)|0,((i/3)|0)%3,i%3]);
const S=V.filter(x=>x.find(Boolean)===1);
const add=(g,h)=>[(g[0]+h[0])%3,(g[1]+h[1])%3,(g[2]+h[2]+g[0]*h[1])%3];
const idx=([x,y,z])=>9*x+3*y+z;
function rank(arr){const p=Array(27).fill(0);let n=0;for(let a of arr){while(a){const i=31-Math.clz32(a);if(!p[i]){p[i]=a;n++;break;}a^=p[i];}}return n;}
function ply(s){
 const adj=V.map(g=>s.reduce((v,h)=>v^(1<<idx(add(g,h))),0));
 function step(b){let o=0;for(let i=0;i<27;i++)if(b>>i&1)o^=adj[i];return o;}
 const clocks=V.map((_,i)=>{let b=1<<i;return Array.from({length:9},()=>{const v=b;b=step(b);return v;});});
 let best;
 outer:for(let a=1;a<27;a++)for(let b=a+1;b<27;b++){const vs=[0,a,b];if(rank(vs.flatMap(x=>clocks[x]))!==27)continue;
 best={vs,ranks:Array.from({length:9},(_,i)=>rank(vs.flatMap(x=>clocks[x].slice(0,i+1))))};break outer;}
 return {adjRank:rank(adj),best,orderDivides9:adj.every((_,i)=>{let b=1<<i;for(let t=0;t<9;t++)b=step(b);return b===(1<<i);})};
}

let K={},best;for(const size of [1,3,5]){
 let invert=0,hit=0,hist={};
 for(let m=0;m<1<<S.length;m++){
  const s=S.filter((_,i)=>m>>i&1); if(s.length!==size) continue;
  const P=ply(s);
  if(P.adjRank!==27)continue;
  invert++;
  if(P.best){hit++;best??={s,...P};}
 }
 K[size]={invert,hit};
}
return {K,best};
})();
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
if(!same(result.K,{1:{invert:13,hit:0},3:{invert:0,hit:0},5:{invert:441,hit:54}})
 || !same(result.best.best,{vs:[0,3,6],ranks:[3,6,9,12,15,18,21,24,27]})
 || !result.best.orderDivides9) throw Error("verification failed");
console.log(result);
```
