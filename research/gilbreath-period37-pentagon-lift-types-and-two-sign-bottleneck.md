# Period 37: pentagon color bags can need two sign queries

The [four-cycle test](https://github.com/eliottcassidy2000/math/blob/9a592761596923ef595e001b1c31b7277793b2a0/research/gilbreath-period37-signed-four-cycle-color-decode.md) finds the first failure of lift-type recovery from colors. In the same signed double cover, a simple quotient pentagon has either two five-cycles or one ten-cycle upstairs, according as the sign XOR is zero or one. There are **3,290,112** signed pentagons, counted once up to dihedral symmetry of the physical cycle.

| Read | Singleton | 2 same | 2 opposite | 3 same | 3 mixed |
|---|---:|---:|---:|---:|---:|
| Cyclic color word | 3,289,284 | 360 | 54 | 0 | 0 |
| Unordered color bag | 3,260,592 | 10,188 | 4,410 | 36 | 72 |

The 54 ambiguous cyclic words form three Frobenius orbits of length 18. Their placement pairs share respectively zero, one, or two direction vertices in batches of 18. For cyclic words, one conditional sign always suffices in an ambiguous fiber. For bags, define a query to return the XOR of the signs on all occurrences of one named color (equal to its ordinary edge sign if the color occurs once). Every ambiguous two-candidate bag needs one query. Exactly **14 of the 72** mixed three-candidate bags need **two** queries; the remaining 58 need one. In all 72 the colors are distinct. A two-input XOR also resolves each of the 14 if arbitrary conditional linear probes, rather than physical individual signs, are allowed.

For instance take sorted colors (2,10,41,113,169). These are the entire fiber:
```
quotient vertices    signs in sorted-color order   lift XOR
4,6,16,8,13          0 1 1 0 1                    1
4,6,9,15,11          0 1 1 0 0                    0
6,9,15,17,16         0 1 0 0 0                    1
```
The middle candidate can be distinguished from the top by color 169, and from the bottom by 41. No single sign distinguishes it from both. Reading 41 and 169, or their XOR with a known correction for the target, settles the fiber.

## Exact replay (JavaScript)

Obtain C[a][b][s] from the [signed quotient color construction](https://github.com/eliottcassidy2000/math/blob/b2c9d5aa08d2b32ddc49b43bf29a32684c2317f6/research/gilbreath-37-clock-antipodal-color-switches-and-three-42-prisms.md), with C symmetric in a,b. All packed keys below are exact integers below 2^53. There are binom(18,5)·12·32 signed cycles. Arrays are sorted to avoid retaining a large object per singleton.

```js
function pentagons(C){
 const perms=x=>x.length?x.flatMap((y,i)=>perms(x.filter((_,j)=>i!==j)).map(A=>[y,...A])):[[]];
 const ps=perms([1,2,3,4]).filter(v=>v[0]<v[3]);
 const bits=Array.from({length:32},(_,k)=>Array.from({length:5},(_,i)=>k>>i&1));
 const key=(w,bag)=>{
   if(bag)return w.slice().sort((a,b)=>a-b).reduce((h,x)=>171*h+x);
   let m=Infinity;
   for(let i=0;i<5;i++)for(const d of [-1,1]){
     let h=0;for(let k=0;k<5;k++)h=171*h+w[(i+d*k+5)%5];
     m=Math.min(m,h);
   }return m;
 };
 const scan=f=>{
  let n=0;
  for(let a=1;a<=18;a++)for(let b=a+1;b<=18;b++)for(let c=b+1;c<=18;c++)
  for(let d=c+1;d<=18;d++)for(let e=d+1;e<=18;e++){
    const V=[a,b,c,d,e];
    for(const pp of ps){
     const v=[a,...pp.map(j=>V[j])], A=v.map((x,i)=>C[x][v[(i+1)%5]]);
     for(const s of bits){
      const w=A.map((x,i)=>x[s[i]]),p=s.reduce((x,y)=>x^y);
      f(key(w,0),key(w,1),p,n++,v,w,s);
     }
    }
  }return n;
 };
 const F=[new Float64Array(3290112),new Float64Array(3290112)];
 if(scan((c,b,p,i)=>{F[0][i]=2*c+p;F[1][i]=2*b+p;})!==3290112)throw Error('size');
 const mixed=[new Map(),new Map()],hist=[{},{}];
 for(let j=0;j<2;j++){
   let a=F[j];a.sort();
   for(let i=0;i<a.length;){
      let k=Math.floor(a[i]/2),n=[0,0];
      while(i<a.length&&Math.floor(a[i]/2)===k)n[a[i++]%2]++;
      let h=n.sort((x,y)=>y-x).join('/');
      hist[j][h]=(hist[j][h]??0)+1;
      if(n[1])mixed[j].set(k,[]);
   }
 }
 scan((c,b,p,i,v,w,s)=>{for(const [j,k] of [c,b].entries())
   if(mixed[j].has(k))mixed[j].get(k).push({v,w,s,p});});
 const layers=[{},{}],orbits=[{},{}],overlap={};
 for(let j=0;j<2;j++){
  const seen=new Set();
  for(const [k,A] of mixed[j]){
   if(!seen.has(k)){
     let u=k,n=0;
     do{seen.add(u);u=key(mixed[j].get(u)[0].w.map(x=>2*x%171),j);n++;}while(u!==k);
     orbits[j][n]=(orbits[j][n]??0)+1;
   }
   let enough=[...new Set(A[0].w)].some(x=>{
     let val=[new Set(),new Set()];
     for(const a of A)val[a.w.reduce((z,w,i)=>z^(w===x?a.s[i]:0),0)].add(a.p);
     return val.every(s=>s.size<=1);
   });
   let r=A.length+'/'+(enough?1:2);
   layers[j][r]=(layers[j][r]??0)+1;
   if(j===0){let n=A[0].v.filter(x=>A[1].v.includes(x)).length;overlap[n]=(overlap[n]??0)+1;}
  }
 }
 return {hist,layers,orbits,overlap};
}
```

For a three-candidate mixed fiber, one candidate has the minority lift type. If no single color separates that candidate from both others, the sets of available colors distinguishing it from each of the two alternatives are disjoint and nonempty. Reading one coordinate from each is necessary and sufficient; equivalently their two-input XOR separates the minority from both. This proves that the replay's one-versus-two test is exhaustive, not a search for one particular adaptive rule.

The archive transfers are the [Mac Lane bracket-change and signed overlap distinction](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923), [Rule 30's across-fold probes](https://github.com/eliottcassidy2000/math/commit/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7), and [K4 comparison fibers](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb). Keep a pentagon's observed order separate from its lift type. This is an auxiliary register result, not an obstruction to categorical coherence or a statement about consecutive primes.
