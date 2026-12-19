# Exact leaf-edge augmentation of K2,5 in the discriminant-725 quartic

Start with K2,5 and add an arbitrary graph L on the five named leaves, with an optional edge between the hubs. Over the discriminant-725 quartic, at most four leaf edges can be added while retaining a signed unit charge on every bond. Without the hub edge, the four-edge possibilities, up to relabeling, are the paw plus an isolated vertex, C4 plus an isolated vertex, P5, and a disjoint triangle and edge. With the hub edge, precisely P5 drops out. All leaf graphs with at most three edges work in either case.

This uses the [complete exceptional-unit menu](https://github.com/eliottcassidy2000/math/blob/d9b4a13ca66fd6b41e82349c8a2013ec7fdc2356/research/lenstra-discriminant-725-exact-ten-and-affine-packs.md), as in the [sharp K2,5 computation](https://github.com/eliottcassidy2000/math/blob/8ff497e1447d1b64e73ae2f1499b47430701c598/research/k25-sharp-quartic-bond-units-discriminant-725.md). Normalize one hub to charge 1 and root at the other. Shores with exactly the first hub and arbitrary leaves are all bonds regardless of the added edges. They leave the same 184 leaf multisets as before. Every other root-free shore is a connected nonempty subset of L; its complement is connected whenever a leaf remains, or, if no leaf remains, exactly when the hubs are adjacent. Thus the augmentation imposes precisely the unshifted unit tests on those leaf-only sets. Check every labeling of a surviving multiset. It is important not to mistake a sorted menu for a named assignment.

The counts by leaf-edge number 0,1,2,3,4 are 1,10,45,120,145 without the hub edge, and 1,10,45,120,85 with it. There are no survivors beyond four edges. Append the following replay to the earlier menu reconstruction after U, O, Z, key and unit have been defined:
```js

const V=U.map(x=>x.map(a=>-a)), memo=new Map(), add=(x,y)=>x.map((v,i)=>v+y[i]);
function ok(x){const k=key(x);if(!memo.has(k))memo.set(k,unit(x));return memo.get(k)}
const configs=[],W=[];
function run(j,S){
 if(W.length===5){configs.push([W.slice(),S]);return;}
 for(let i=j;i<V.length;i++){
  const T=S.map(x=>add(x,V[i]));
  if(T.every(x=>ok(add(x,O)))){W.push(i);run(i,S.concat(T));W.pop();}
 }
}
run(0,[Z]);
const E=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);
const pop=x=>x?1+pop(x&(x-1)):0;
const count=Array.from({length:2},()=>Array(11).fill(0)), shapes=[new Set(),new Set()];
const P=[];function perm(a){if(a.length===5){P.push(a);return;}for(let i=0;i<5;i++)if(!a.includes(i))perm([...a,i]);}perm([]);
const ind=Array.from({length:5},()=>Array(5).fill(0));E.forEach(([i,j],k)=>ind[i][j]=ind[j][i]=1<<k);
const canon=g=>Math.min(...P.map(p=>E.reduce((m,[i,j],k)=>m|(g>>k&1?ind[p[i]][p[j]]:0),0)));
for(let g=0;g<1024;g++){
 const A=[0,0,0,0,0];
 E.forEach(([i,j],k)=>{if(g>>k&1){A[i]|=1<<j;A[j]|=1<<i;}});
 const req=[];
 for(let h=1;h<32;h++)if(pop(h)>1){
  let q=h&-h,s=q;
  while(q){const b=q&-q;q^=b;const y=h&A[31-Math.clz32(b)]&~s;s|=y;q|=y;}
  if(s===h)req.push(h);
 }
 for(let a=0;a<2;a++){
  const R=req.filter(h=>a||h!==31);
  if(P.some(p=>configs.some(x=>R.every(h=>{
   let t=0;for(let i=0;i<5;i++)if(h>>i&1)t|=1<<p[i];
   return ok(x[1][t]);
  })))){
   count[a][pop(g)]++;if(pop(g)===4)shapes[a].add(canon(g));
  }
 }
}
if(String(count[0])!=='1,10,45,120,145,0,0,0,0,0,0'||String(count[1])!=='1,10,45,120,85,0,0,0,0,0,0')throw Error('counts');
console.log(shapes.map(S=>[...S].sort((a,b)=>a-b).map(g=>E.filter((_,k)=>g>>k&1))));

```

This is a single-field calculation, not a classification of arbitrary graphs over the field. The 60 missing labeled four-edge configurations are exactly the 5!/2 orders of P5. The additional hub edge changes just one potential bond, the full connected leaf shore, yet destroys that entire family.
