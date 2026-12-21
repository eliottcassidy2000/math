# Depth eleven: exact minima among triangular clock quotients

The [sharp twelve-letter presentation threshold](https://github.com/eliottcassidy2000/math/blob/6bc1d326141c42628ce35eb366c067c603dd6e1e/research/gauss-triangular-clock-sharp-presentation-depth.md) leaves open whether a nonquotient model wins at depth eleven. The reference minima among **genuine quotients** are:
- Nonhalting seed: order 1008, with dihedral rotation order 8 and Eisenstein ideal (5+ζ) of norm 21.
- Halted order-five seed: order 1110, with dihedral rotation order 5 and ideal (7+3ζ) of norm 37.

The parameters are unique up to associate and conjugate choices of the ideal generator. The first is what the eventual odd-depth formula predicts at eleven. The second exceeds it by 102 when comparing the halted and nonhalting branches. These are not lower bounds on general marked models.

Actual quotient models split by the coprime-center argument of the [cubic law](https://github.com/eliottcassidy2000/math/blob/1c30b9cbfd748df955f61480d1f989291fa17fe0/research/triangular-halting-clock-sharp-local-finite-model-growth.md). At eleven pure rotation is still detected (word length seven); for the infinite branch all rotation orders m≤5 are excluded by the t^m length m+6 witnesses, and on the finite branch the detected rotation keeps full prime order five. The triangular factor keeps nontrivial action: otherwise it would kill 2(ζ−1), realized as a pure triangular translation by four a letters and a six-step b tour with parity placements balancing the dihedral displacement. Thus the order is 6m·N(I).

Normalize the principal ideal generator to h+yζ with 0≤y≤h/2 using units and conjugation. Conjugation of the lattice corresponds to inverting b, so preserves word-budget feasibility. Its norm is at least 3h²/4, so order≤2000 forces h≤14 for either branch (in fact a smaller bound holds using m≥5). The period search through 168 also suffices under the same cap because m≥5, and every candidate with larger m costs more than the exhibited minima in any case: to compete with 1110 it cannot exceed 185, and the halted branch fixes m=5; for the infinite branch its witness is 1008, giving m≤168. The 2000 cap is just a convenient looser search with those justified period bounds.

The following exact breadth-first replay reads all word identities and nonidentities through depth eleven. In a word state (d,x,y,j), d is the integer dihedral displacement, x+yζ the triangular translation, j the phase mod six. Reduction of both coordinates is exact. To test ideal membership multiply x+yζ by the conjugate of the chosen generator and check divisibility of both coefficients by its norm.
```js
const all=new Map([["0,0,0,0",[0,0,0,0]]]);let last=new Map(all);
for(let l=1;l<=11;l++){
 const next=new Map();
 for(const [d,x,y,j] of last.values()){
  const s=j&1?-1:1,u=[1,0,-1][j%3],v=[0,1,-1][j%3];
  for(const w of [[d+s,x+u,y+v,j],[d-s,x-u,y-v,j],[d,x,y,(j+1)%6],[d,x,y,(j+5)%6]]){
   const k=String(w);if(!all.has(k)){all.set(k,w);next.set(k,w);}
  }
 }last=next;
}
for(const p of [0,5]){
const A=[...all.values()].filter(([d,x,y,j])=>!j&&((p?d%p:d)||x||y));
let best=Infinity,win=[];
for(let m=1;m<=168;m++)for(let h=1;h<=14;h++)for(let y=0;y<=h/2;y++){
 if(p&&m!==p)continue;
 const N=h*h-h*y+y*y,cost=6*m*N;if(cost>2000||cost>best)continue;
 if(A.some(([d,u,v])=>d%m===0&&((h-y)*u+y*v)%N===0&&(h*v-y*u)%N===0))continue;
 if(cost<best){best=cost;win=[];}win.push([m,h,y]);
}
if(String([best,win])!==(p?'1110,5,7,3':'1008,8,5,1'))throw Error(String([p,best,win]));
}
```
