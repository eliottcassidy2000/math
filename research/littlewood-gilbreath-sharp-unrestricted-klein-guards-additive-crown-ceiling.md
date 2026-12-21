# Sharp guard bounds without the one-shore restriction

Two finite refinements of the arithmetic tensor lifts. Neither claims a prime occurrence.

## The Klein-four cube needs five guards even without a switch architecture

In the [192-form lift](https://github.com/eliottcassidy2000/math/blob/4c6d2d807ea390463b82a46cc2ed8ed1561f7202/research/nemenyi-gilbreath-klein-four-single-parameter-prime-cube.md), choose the first retained offset in all four pairs (6,10), (12,16), (30,34), (36,40) and keep the history 3343. On this one tape the five odd sites which survive the 1155 wheel but must be excluded are
`{-8,10,16,34,40}`.
Every nonzero pairwise difference of these five integers is 7-smooth: explicitly the distinct differences are 6, 18, 24, 30, 42, 48. Therefore no additional prime above 11 can eliminate two holes in this tape, even if every prime phase is allowed to depend arbitrarily on all four switch coordinates. Five additional primes are necessary, and their largest is at least 29. The cited construction already attains both bounds. This extends sharpness beyond the one-prime-per-switch architecture.

The individual corners have sharp guard counts `5,4,5,4,4,3,4,3,4,5,4,5,3,4,3,4` in binary mask order, least significant bit switching (6,10). The only allowed double guards are 17 covering {6,40}, 19 covering {−8,30}, and 13 covering {10,36}. For a given corner all its available doubles are disjoint, and all remaining holes can be covered by distinct large primes. No triple is possible. This is a local lower bound even before one imposes joint admissibility or additivity on the roots.

## The crown's largest guard still must be at least 29 under arbitrary additive phases

In the [99-form crown](https://github.com/eliottcassidy2000/math/blob/f93766a878982b3de7ef72c0b3a600a8571c3e87/research/littlewood-gilbreath-crown-admissible-99-tuple-shore-guards.md), now allow each prime's phase table to have the arbitrary form `r_ij=u_i+v_j mod p`, not just to depend on one shore. Suppose no prime above 23 is used; the only possible guard primes are 13, 17, 19, 23. In each of the first seven corners in row-major order, the only possible double guard from this menu is at 17 (the replay checks this). Five holes and only four primes force the double at 17. The first two rows both force residues (9,5,9). The first corner of row three forces residue 9. Additivity therefore forces the same (9,5,9) on the third row as well.

Remove the two guarded sites in each corner. Each of the first seven corners now needs one nonempty guard from **each** of the remaining three primes. The replay enumerates all residue tables under those necessary nonempty-mask constraints; write the first row (a,b,c) and two subsequent row differences x,y. The numbers of distinct masks for 13, 19, 23 are respectively **2, 4, 19**, and none of the 152 triples covers all 27 residual holes. Thus the old upper bound 29 is sharp even when primes may depend additively on both shores. No claim is made about the guard ceiling if the roots need not be additive.

### Replay

The first block checks the Klein-four double guards without making an architecture assumption. The second checks the crown.
```js
const U=[-26,-20,-14,-6,0,6,10,12,16,22,24,30,34,36,40,42], pairs=[[6,10],[12,16],[30,34],[36,40]];
const P=[13,17,19,23,29,31,37,41,43,47,53,59,61,67];
const W=Array.from({length:35},(_,i)=>-26+2*i).filter(x=>[3,5,7,11].every(p=>(997+x)%p));
const ans=[];
for(let k=0;k<16;k++){
 const H=[-8,...pairs.map(([a,b],i)=>k>>i&1?a:b)];
 const A=U.filter(t=>!H.includes(t)); const C=new Map;
 if(W.filter(t=>!A.includes(t)).sort((a,b)=>a-b).join()!==H.slice().sort((a,b)=>a-b).join())throw Error("base wheel");
 for(let p of P)for(let x of H)if(A.every(y=>(y-x)%p)){
   let h=H.filter(y=>(y-x)%p===0);
   if(h.length>1)C.set([p,...h].join(),h);
 }
 const all=[...C.values()].flat();
 if(all.length!==new Set(all).size||[...C.values()].some(h=>h.length!==2))throw Error("overlap");
 ans.push(5-C.size);
}
if(ans.join()!=="5,4,5,4,4,3,4,3,4,5,4,5,3,4,3,4")throw Error("guard count");
```
```js
const res=(()=>{

const A=[[0,6,10,22,28],[0,6,10,18,28],[0,6,18,22,28]];
const B=[[28,36,46,52,60,66,78],[28,40,42,52,60,66,78],[28,40,46,52,60,66,78]];
const T=A.map(a=>B.map(b=>[...new Set(a.concat(b))]));
const U=[...new Set(A.concat(B).flat())];
const old=[3,5,7,11],W=Array.from({length:40},(_,i)=>2*i).filter(t=>old.every(p=>(t+271)%p));
const H=T.map(L=>L.map(u=>W.filter(t=>!u.includes(t))));
const mod=(a,p)=>(a%p+p)%p, pop=x=>x.toString(2).replace(/0/g,"").length;
const P=Array.from({length:98},(_,i)=>i+2).filter(p=>Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d));

for(let k=0;k<7;k++){
 let i=Math.floor(k/3),j=k%3,G=new Set;
 for(let p of [13,17,19,23])for(let x of H[i][j])if(T[i][j].every(y=>mod(y-x,p))){
  if(H[i][j].filter(y=>!mod(y-x,p)).length>1)G.add([p,mod(-x,p)].join());
 }
 if([...G].join()!==[17,[9,5,9][j]].join())throw Error("forced 17");
}

const fixed=[9,5,9],D=H.map(L=>L.map((h,j)=>h.filter(t=>mod(t+fixed[j],17))));
const forced=[0,1,2,3,4,5,6],all=(1<<27)-1;
if(D.some(L=>L.some(h=>h.length!==3)))throw Error("residual");
function tables(p){
 const V=D.map((L,i)=>L.map((h,j)=>Array.from({length:p},(_,r)=>{
   if(T[i][j].some(t=>!mod(t+r,p)))return -1;
   let m=h.reduce((m,t,k)=>m|(+!mod(t+r,p)<<(9*i+3*j+k)),0);
   return !m&&forced.includes(3*i+j)?-1:m;
 })));
 const R=new Map(),Q=Array.from({length:p},(_,i)=>i);
 for(let a of Q)if(V[0][0][a]>=0)for(let b of Q)if(V[0][1][b]>=0)for(let c of Q)if(V[0][2][c]>=0)
 for(let x of Q)if(V[1][0][(a+x)%p]>=0&&V[1][1][(b+x)%p]>=0&&V[1][2][(c+x)%p]>=0)
 for(let y of Q)if(V[2][0][(a+y)%p]>=0&&V[2][1][(b+y)%p]>=0&&V[2][2][(c+y)%p]>=0){
 let m=V[0][0][a]|V[0][1][b]|V[0][2][c]|V[1][0][(a+x)%p]|V[1][1][(b+x)%p]|V[1][2][(c+x)%p]|V[2][0][(a+y)%p]|V[2][1][(b+y)%p]|V[2][2][(c+y)%p];
 R.set(m,[a,b,c,x,y]);
 }
 return [...R];
}
const P0=[13,19,23],G=P0.map(tables),J=[];
for(let [a,A] of G[0])for(let [b,B] of G[1])for(let [c,C] of G[2])if((a|b|c)===all)J.push([A,B,C]);
return {D,masks:G, J};
})();
if(res.masks.map(x=>x.length).join()!=="2,4,19"||res.J.length)throw Error("crown ceiling");
```
