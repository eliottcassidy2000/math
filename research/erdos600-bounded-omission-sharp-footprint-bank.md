# Sharp footprint compression for Erdős #600 link rectangles

The [omitted-cross union law](https://github.com/eliottcassidy2000/math/blob/8d6d8edeccf3879dcd7a3e6adaf1858ff8d6ed12/research/erdos600-omitted-crosses-arbitrary-link-union-law.md) keeps a single common missed cell across all links. The same idea gives a sharp certificate budget when each link may omit **up to a rows and b columns**.

A link's full footprint is (R\Aᵢ)×(C\Bᵢ), with |Aᵢ|≤a, |Bᵢ|≤b on a fixed labeled board. For every t≥1, some subfamily of at most **t(a+1)(b+1)** links preserves at every cell the number of covering links **capped at t**. In particular (a+1)(b+1) links preserve the entire footprint union, and taking t=e+1 preserves which cells are still covered under every choice of at most e link erasures. Repeated footprints can be separate links for the capped counts. The bound is sharp even with a board strictly larger on both shores than the sharp example's small core.

This is a certificate for physical footprints and exterior reserves; it says nothing about which cells an individual cap-two flow can actually fill.

## Polynomial selection

Label the rows and columns by distinct scalars within each shore. Use a field large enough for the labels, or use rational labels. Associate to link i the polynomial
```
F_i(X,Y) = ∏_{r∈A_i}(X−r) ∏_{c∈B_i}(Y−c).
```
This is nonzero at exactly the cells in its footprint. All F_i lie in a space of dimension (a+1)(b+1), since the degree is bounded separately in each coordinate. Select an actual basis from the supplied polynomials. At a cell where some link is nonzero, at least one basis member must also be nonzero: evaluation is a linear functional. Thus the basis preserves every hole, not just the number of holes.

Remove the selected links and repeat for t rounds, or until the family is empty. At any cell, if a covering link remains at the start of a round, at least one is selected that round. Thus if fewer than t are selected there, all covering links must have been selected; otherwise the capped count is t. This proves the bound. The same proof works on a product of any number of shores, with the product of the separate degree bounds plus one as the one-round budget. With nonuniform omission limits one can use the union of the permitted monomial exponent boxes instead of their enclosing box.

Sharpness: put a core of a+1 rows and b+1 columns inside the board. For each core cell take t labeled copies of the footprint omitting its other a core rows and its other b core columns. At that core cell exactly its t copies are nonzero, so every copy is necessary. In the one-row/one-column case four links are necessary even though a nonstar instance can already have at most two common holes after its first two disjoint omissions.

## Count exterior holes without scanning the grid

After selecting a one-round basis, choose any retained link 0. All holes are in the cross on A₀ and B₀. For r∈A₀, the missed columns are precisely the intersection of Bᵢ over retained i with r∉Aᵢ. With no relevant i, use the whole column shore. For c∈B₀, count the intersection of Aᵢ over i with c∉Bᵢ, excluding A₀ because those rows were already counted. This gives the exact exterior count in at most a+b intersections of lists. It can be applied to a basis computed modulo a suitable prime; it does not require representing all board cells in the elimination.

This is the support-side version of keeping a shared marked state in the [Pell exponent join](https://github.com/eliottcassidy2000/math/blob/9eea732e7156c29d07722866a385f3e02186ab9b/research/collatz-common-exponent-shared-digit-tree-and-cycle-tests.md). It also complements the [switching-minor contact bank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/410463695a152ed8c9152a65868f087366c7abe5/sources/project04-switching-smith-minors-pruned-lower-envelope.md): here repeated basis selection preserves a capped contact count, not just one surviving witness.

## Exact replay

```js

const P=101,mod=x=>((x%P)+P)%P;
const inv=Array.from({length:P},(_,i)=>{for(let j=1;j<P;j++)if(i*j%P===1)return j;return 0;});
function poly(S,d){
 let z=[1];
 for(const r of S){let w=Array(z.length+1).fill(0);for(let i=0;i<z.length;i++){
  w[i]=mod(w[i]-z[i]*r);w[i+1]=mod(w[i+1]+z[i]);
 }z=w;}
 return [...z,...Array(d+1-z.length).fill(0)];
}
function retain(F,a,b,t){
 let U=F.map((_,i)=>i),keep=[];
 const v=F.map(([A,B])=>poly(A,a).flatMap(x=>poly(B,b).map(y=>mod(x*y))));
 for(let j=0;j<t&&U.length;j++){
  const base=[],rest=[];
  for(const i of U){
   let w=v[i].slice(),yes=false;
   for(let h=0;h<w.length;h++)if(w[h]){
    if(base[h]){let f=w[h];for(let k=h;k<w.length;k++)w[k]=mod(w[k]-f*base[h][k]);}
    else {let f=inv[w[h]];base[h]=w.map(x=>mod(x*f));keep.push(i);yes=true;break;}
   }
   if(!yes)rest.push(i);
  }
  U=rest;
 }
 return keep;
}
function count(F,r,c){return F.reduce((s,[A,B])=>s+(!A.includes(r)&&!B.includes(c)?1:0),0);}
function exactHoles(F,n,m){
 if(!F.length)return n*m;const [A0,B0]=F[0];
 function inter(D,R){return R.reduce((d,a)=>d.filter(x=>a.includes(x)),D);}
 return A0.reduce((s,r)=>s+inter(Array.from({length:m},(_,i)=>i),F.filter(([A])=>!A.includes(r)).map(([,B])=>B)).length,0)
 +B0.reduce((s,c)=>s+inter(Array.from({length:n},(_,i)=>i).filter(r=>!A0.includes(r)),F.filter(([,B])=>!B.includes(c)).map(([A])=>A)).length,0);
}
function check(F,a,b,t,n,m){
 const ids=retain(F,a,b,t), G=ids.map(i=>F[i]);
 if(G.length>t*(a+1)*(b+1))throw Error('dimension');
 let holes=0;
 for(let r=0;r<n;r++)for(let c=0;c<m;c++){
  let x=count(F,r,c),y=count(G,r,c); if(!x)holes++;
  if(Math.min(x,t)!==Math.min(y,t))throw Error('count');
 }
 if(exactHoles(G,n,m)!==holes)throw Error('hole formula');
 return G.length;
}
let state=314159;
const rnd=n=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state%n;};
function sample(n,k){let s=new Set;while(s.size<k)s.add(rnd(n));return [...s];}
for(let q=0;q<2048;q++){
 const n=3+rnd(6),m=3+rnd(7),a=rnd(n),b=rnd(m),t=1+rnd(4);
 const F=Array.from({length:1+rnd(64)},()=>[sample(n,rnd(a+1)),sample(m,rnd(b+1))]);
 check(F,a,b,t,n,m);
}
for(let a=0;a<=4;a++)for(let b=0;b<=4;b++)for(let t=1;t<=4;t++){
 let n=a+3,m=b+3, F=[];
 for(let r=0;r<=a;r++)for(let c=0;c<=b;c++)for(let z=0;z<t;z++)
  F.push([Array.from({length:a+1},(_,i)=>i).filter(i=>i!==r),Array.from({length:b+1},(_,i)=>i).filter(i=>i!==c)]);
 if(check(F,a,b,t,n,m)!==t*(a+1)*(b+1))throw Error('sharpness');
}
console.log('2048 random banks and 100 exact sharp examples');

```
