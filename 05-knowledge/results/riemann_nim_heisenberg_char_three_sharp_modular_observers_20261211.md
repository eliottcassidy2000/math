# Same 27-vertex tournament, different field: six modular observers

The [27-vertex Heisenberg tournament](riemann_nim_nonabelian_tournament_translation_observer_bound_20261211.md) needs three simultaneous observers in characteristic two when all its regular translations are protected. Over F₃ it needs **exactly six**, and a reversible update reaches the information-theoretic minimum of **five time steps**. A permutation clock from a group element needs nine observers. Thus the abelian exponent-quotient rule cannot be extrapolated to nonabelian modular transport.

## Lower bound from a central square

Let H be the exponent-three Heisenberg group on x,y,z, with xy=z yx and z central. Its 27 sites are one free left-translation orbit. Every equivariant linear update on their field words is right multiplication in A=F₃[H]. Write w=z−1. It is central, w³=0, and A is free of rank nine over F₃[w]/w³ by placing the group elements in the nine central cosets. The quotient A/wA is commutative.

After removing the scalar augmentation from an update, let u be its augmentation-zero multiplier. In A/w²A every commutator is central: it belongs to wA/w²A, whose commutators vanish. In characteristic three, cubing is additive whenever the commutator is central; expand (a+b)³ and collect the mixed terms, each of which vanishes by the centrality and a factor of three. Since every group element has cube one, u³=0 in A/w²A. Therefore right multiplication by u³ has image in the nine-dimensional w²A and kernel dimension at least eighteen. For any linear N, dim ker N³≤3 dim ker N; consequently dim ker(u)≥6. On that eigenspace of the original update, every temporal reading is a scalar multiple of the first. Six simultaneous observers are necessary even if the update need not be reversible.

## A reversible update attaining both minima

Take u=1+x+y and update by right multiplication by 1+u. Directly collecting the two mixed words in the cube gives
```
u³ = (1+z+z²)(x²y+xy²) = w² v,  v=x²y+xy² .
```
The factor v is a unit: its augmentation is two, hence its image in the local commutative quotient A/wA is a unit, and units lift across a nilpotent ideal. In particular u⁶=0, so 1+u is invertible. Mod w, multiplication by u is multiplication by X+Y in F₃[X,Y]/(X³,Y³). Changing the two linear coordinates puts this into multiplication by X, with ranks six and three at its first and second powers. Therefore on A the ranks at powers three, four and five are nine, six and three.

Multiplication by u has kernel contained in wA, since its cube is w² times a unit. In the Smith diagonal over F₃[w]/w³ there are six unit entries (rank six mod w) and the other three cannot be zero, as otherwise the kernel would contain a primitive vector. Each remaining entry contributes at least one to the F₃-rank, giving rank at least 21. The lower bound on the kernel gives the reverse inequality. In Jordan form the six blocks have total length 27 and rank nine at power three, so each length is at least three. Ranks at powers four, five and six then force lengths 6,6,6,3,3,3.

Pair one length-six chain A_0,…,A_5 with one length-three chain B_0,…,B_2, in the orientation where a read of index i at time t sees index i+t (and zero after the chain). Use two observers, A_0 and B_0+A_2. The first five times see A_0,…,A_4 directly; the second observer at times zero to two gives all B's after subtracting known A's, and at time three gives A_5. Do this for the three pairs. Using 1+u instead of u leaves the span of the first five powers unchanged by the triangular binomial identity. The six observers recover 27 words in five readings per observer, and four readings could cover only 24 words. For a site permutation commuting with left regular action, the permutation is a single group right translation; every nonidentity such clock is nine cycles of length three and needs nine observers. The linear mixing improvement is genuinely modular.

This is a measurement theorem for the same Cayley tournament action over a different field, not a claim that the characteristic-three board is binary Nim.

## Exact replay

Compute the Heisenberg multiplication table, the ranks of the powers of u, and the full rank of the five-time observer matrix in Jordan coordinates.

```js
console.log((function(){
const V=[];for(let x=0;x<3;x++)for(let y=0;y<3;y++)for(let z=0;z<3;z++)V.push([x,y,z]);
const e=(x,y,z)=>9*x+3*y+z;
const table=V.map(([x,y,z])=>V.map(([a,b,c])=>e((x+a)%3,(y+b)%3,(z+c+x*b)%3)));
const add=(x,y)=>x.map((a,i)=>(a+y[i])%3);
const mult=(a,b)=>{const out=Array(27).fill(0);for(let i=0;i<27;i++)if(a[i])for(let j=0;j<27;j++)if(b[j]){const k=table[i][j];out[k]=(out[k]+a[i]*b[j])%3;}return out;};
const mat=x=>table.map(row=>{let a=Array(27).fill(0);for(let j=0;j<27;j++)a[row[j]]=x[j];return a;});
const rank=A=>{let c=0;for(let j=0;j<27;j++){
 const i=A.findIndex((x,i)=>i>=c&&x[j]);if(i<0)continue;
 [A[i],A[c]]=[A[c],A[i]];
 if(A[c][j]===2)A[c]=A[c].map(x=>2*x%3);
 for(let i=c+1;i<A.length;i++)if(A[i][j]){
  const u=A[i][j];A[i]=A[i].map((x,l)=>(x+6-u*A[c][l])%3);
 }c++;
}return c;};
const b=k=>Array.from({length:27},(_,i)=>+(i===k));
const test=u=>{const R=[];let x=u;
for(let i=0;i<27;i++){const q=rank(mat(x));R.push(q);if(!q)break;x=mult(x,u);}return R;};
const u=add(b(0),add(b(9),b(3))),powers=test(u);
const rows=[];
for(let t=0;t<5;t++)for(let i=0;i<3;i++){
 const v=9*i,w=Array(27).fill(0),y=w.slice();
 w[v+t]=1;
 if(t<3)y[v+6+t]=1;
 if(t+2<6)y[v+t+2]=1;
 rows.push(w,y);
}
if(JSON.stringify(powers)!=="[21,15,9,6,3,0]"||rank(rows)!==27)throw Error("rank");
return {powers,fiveTimeObserverRank:rank(rows)};
})());
```
