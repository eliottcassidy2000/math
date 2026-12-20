# Three erasures: naming the nine CM rows symmetrically costs 21 lanes

The [18-lane exclusion](https://github.com/eliottcassidy2000/math/blob/27598fb40df3481e35ace38cca8fe30d10f5ba4b/research/riemann-elliptic-three-erasure-eighteen-lane-obstruction.md) and [20-lane construction](https://github.com/eliottcassidy2000/math/blob/fae207d670f78dd6993b9f5e8da44f7272f482ef/abstract-concepts/elliptic-three-erasure-twenty-lane-affine-repair.md) leave an unrestricted gap. With a transitive symmetry of the nine named CM rows, the exact answer is instead **21**. Thus every optimal unrestricted bank breaks the transitive symmetry, whether the unresolved 19-lane case exists or not.

This is a finite certificate about which cofinite trace streams identify an isogeny class after whole-lane erasures. It does not address finite rank tests.

## The divisibility obstruction

Take the binary lane columns as a set of distinct nonzero vectors of \(\mathbb F_2^9\). Suppose the subgroup of coordinate permutations preserving this set acts transitively on the nine named rows. A Sylow 3-subgroup containing a Sylow 3-subgroup of a point stabilizer still acts transitively: its orbit length is the 3-part of the index 9, hence 9. Every column orbit under that subgroup consequently has size divisible by 3 except the constant columns. Zero is not a lane. There is only one possible singleton: the all-ones column.

The all-ones column lies outside **every** named split hyperplane, and can be removed without changing any of the nine split-side distance tests. Those tests already imply the ambient erasure condition: for a nonzero row combination choose a named unit coefficient vector different from that combination, then its evaluations on the corresponding split side have weight at least four. Thus a 19-lane transitive bank, which must contain the all-ones lane, would yield a forbidden 18-lane bank. A 20-lane bank cannot be transitive at all because 20 is 2 modulo 3.

## Witness and finite census

Index the row names cyclically. Take the union of the cyclic orbits with initial binary masks 3, 11 and 73 (with the low bit the first row). The orbit sizes are 9, 9 and 3. The split-side distance is exactly four; by cyclic symmetry only the first row needs to be checked, over all 255 nonzero combinations of the other rows. The replay verifies this, an elementary-abelian witness, and the following counts of invariant 21-lane banks for **fixed** regular actions (not isomorphism-class counts and not disjoint families):

| Fixed row action | invariant 21-lane banks passing the three-erasure condition |
|---|---:|
| Cyclic 9-cycle | 6 |
| Translations of the \(3\times3\) grid | 75 |

These regular actions suffice to account for transitive symmetry up to row relabeling. A transitive 3-group on nine points has a central order-three element. It has no fixed point and partitions the nine points into three blocks of size three. An element moving the blocks has order three or nine, the largest possible 3-power order on nine letters. In the order-nine case it is a 9-cycle; otherwise it and the central element generate a regular \(C_3\times C_3\). Therefore every transitive-bank stabilizer contains one of these two types. The exact lower bound itself only needs the Sylow orbit divisibility, not the census.

## Standalone replay

```js
const text=console.log;

const pc=new Uint8Array(512);for(let i=1;i<512;i++)pc[i]=pc[i>>1]^(i&1);
const inputs=[[Array.from({length:9},(_,j)=>(j+1)%9)],[Array.from({length:9},(_,j)=>3*Math.floor(j/3)+(j+1)%3),Array.from({length:9},(_,j)=>(j+3)%9)]];
const result=[];
for(let t=0;t<inputs.length;t++){
 const act=inputs[t], T=act.map(g=>Array.from({length:512},(_,s)=>g.reduce((m,x,i)=>m|(((s>>i)&1)<<x),0)));
 const O=[], Seen=new Set();for(let s=1;s<512;s++)if(!Seen.has(s)){let l=[s];Seen.add(s);for(let i=0;i<l.length;i++)for(const a of T)if(!Seen.has(a[l[i]])){Seen.add(a[l[i]]);l.push(a[l[i]]);}O.push(l);}
 const W=O.map(L=>Uint8Array.from({length:255},(_,i)=>L.reduce((p,a)=>p+(!(a&1)&&pc[a&(2*(i+1))]),0)));
 const S=new Uint8Array(255), X=[];
 const hist={},small={},rowWeights={};let witness=null;
 const order=O.map((_,i)=>i).sort((a,b)=>O[b].length-O[a].length);
 function go(j,n){
  if(n>=18){
    const k=Math.min(...S); const h=hist[n]??={};h[k]=(h[k]??0)+1;
    if(n===19&&k===3){const w=X.flatMap(i=>O[i]).filter(a=>a&1).length;rowWeights[w]=(rowWeights[w]??0)+1;}
    if(n===21&&k>=4&&!witness)witness=X.flatMap(i=>O[i]);
  }
  for(let k=j;k<O.length;k++){
   const i=order[k],m=n+O[i].length;if(m>21)continue;
   X.push(i);for(let u=0;u<255;u++)S[u]+=W[i][u];go(k+1,m);for(let u=0;u<255;u++)S[u]-=W[i][u];X.pop();
  }
 }
 go(0,0);result.push({t,hist,rowWeights,witness});
}
text(result);

if(result[0].hist[21][4]!==6||result[1].hist[21][4]!==75||
   result.some(x=>x.hist[19][4]||x.hist[20]))throw Error("census");
```
