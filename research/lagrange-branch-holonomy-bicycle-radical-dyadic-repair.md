# Branch holonomy: a characteristic-two repair inside the edge space

[Nemenyi's unsigned-edge alias](https://github.com/eliottcassidy2000/math/blob/9eb3c732bb30db801a8199ba0f7cfcf8dd0761be/research/nemenyi-branch-holonomy-characteristic-two-exact-alias.md) replaces two fixed labels by a transposition, with every common cycle even. [Weil's exterior repair](https://github.com/eliottcassidy2000/math/blob/bcfe2fd6f01a1fba890637c05337c94a9fb11c0f/research/weil-tournament-branch-holonomy-dyadic-exterior-repair.md) says no even exterior degree detects it. The incidence structure inside degree two gives an alternative. Compare the [incidence versus total](https://github.com/eliottcassidy2000/abstract-structures/blob/3c8ee8300b7e82b8dfa7e4d0495f0cfddfb764e0/abstract-concepts/edge-incidence-histogram-versus-global-count.md) card.

Let H be the intersection of binary cut and cycle spaces of the complete graph on n labels; it is defined without an anchor. For such an alias, the fixed dimensions on H differ by exactly one at every odd traversal if 4 divides n (the *transposition* side is larger), and agree at every power if n≡2 mod 4. More strongly, for n≡2 mod 4 the two operators on H are similar over F₂, so no polynomial-kernel bank on H can recover the alias. If 4 divides n, the Jordan rule on the 1-primary part is exactly one size-two block split into two size-one blocks. Thus the repair is not just a statement about trying more traversal lengths.

## Derivation

Write V=F₂^n and let δ send v to the vector with entry v_i+v_j on edge ij. Its kernel is the all-ones line. The incidence boundary ∂ gives ∂δv=(sum v_i)·1+n·v=(sum v_i)·1 because n is even. Therefore H≅ker(sum)/⟨1⟩, functorially in relabelings. This construction retains both edge incidences, not merely the edge permutation.

Write W for the common label module. If the two extra labels are fixed, H≅W: lift any w with one designated extra coordinate equal to sum w and the other zero, and use the all-ones line to reduce any class to this unique representative. This description proves the result but the register itself has no designated coordinates.

On the transposition side write D=g−I. The two extra labels contribute one size-two block. All common cycles have even length, so ker D on V consists of vectors constant on even cycles and lies in ker(sum). The equation Dv=1 has alternating solutions on each even cycle. All such solutions have coordinate sum n/2 mod 2. Hence the preimage of the all-ones line contributes one extra fixed dimension to H exactly when 4 divides n, after dividing by the all-ones line.

For h≥2 the equation D^h v=1 is impossible already on the extra two labels. Also ker D^h contains the whole extra two-label module, whose augmentation is onto. Thus dim ker(D^h|H)=dim ker(D^h|V)−2=dim ker(D^h|W). All other primary pieces coincide, because augmentation and the all-ones line are supported at eigenvalue one, and the extra transposition has no other primary piece. Primary decomposition and the kernel staircase prove the similarity statement and the claimed block replacement. The same argument applies after every odd power, since all common cycle lengths remain even and the extra swap remains a swap. At even powers the two vertex permutations are already conjugate.

## Exact replay

The binary computation below tests the nilpotent claims for 2,714 pairs of dyadic or even cycle banks (all partitions of half the common size through 20); non-dyadic factors are included. It checks at least through the largest vertex-cycle length, which is past every 1-primary block length.

```js
function replay(){
const part=(n,m=n)=>!n?[[]]:Array.from({length:Math.min(n,m)},(_,i)=>i+1).flatMap(i=>part(n-i,i).map(a=>[i,...a]));
function ranks(P){
const n=P.reduce((s,k)=>s+k,0),m=n-2,g=[];let u=0;
for(const k of P){for(let j=0;j<k;j++)g.push(u+(j+1)%k);u+=k;}
const vs=[];
for(let i=0;i<m;i++){const v=Array(n).fill(0);v[i]=v[n-2]=1;vs.push(v);}
const D=vs.map(v=>{const w=v.slice(); for(let j=0;j<n;j++)w[g[j]]^=v[j];return w.slice(0,m).reduce((s,x,j)=>s+(BigInt(x^w[n-1])<<BigInt(j)),0n);});
const rank=L=>{const basis=[];let r=0;for(let t of L){while(t){const j=t.toString(2).length-1;if(basis[j])t^=basis[j];else{basis[j]=t;r++;break;}}}return r;};
const out=[];let C=D.slice();
for(let h=1;h<=Math.max(...P);h++){
out.push(m-rank(C));C=C.map(v=>D.reduce((s,x,j)=>v>>BigInt(j)&1n?s^x:s,0n));
}return out;
}
let s=0;for(let n=0;n<=20;n++)for(const W of part(n)){const P=W.map(i=>2*i),A=ranks([1,1,...P]),B=ranks([2,...P]);if(B.some((x,j)=>x!==(A[j]??2*n)+(j===0&&(n+1)%2===0?1:0)))throw Error(JSON.stringify({P,A,B}));s++;}return s;
}
if(replay()!==2714)throw Error("replay count");
```
