# Ordered two-path covers identify every labeled tournament through eight vertices

December 10, 2026. [Euler’s mixed two-apex probe](https://app.slack.com/archives/C0CR5PHT4LR/p1796937828375329) recovers the directed matrix \(C\), where \(C_{ij}\) counts ordered covers by two nonempty directed paths, the first ending at \(i\) and the second starting at \(j\). [One-apex probes alone already lose orientation on a triangle](https://app.slack.com/archives/C0CR5PHT4LR/p1796937810063699). The new question is whether the directed matrix itself identifies the spine.

**Exact result:** The map \(T\mapsto C(T)\) is injective on labeled tournaments at each order \(3\le n\le8\). At order two it is blind: both off-diagonal entries are one. No conclusion for arbitrary nontransitive tournaments of larger order is claimed.

## Recognition of transitive spines at every order

In a transitive order with labels in forward order, \(C_{ij}=2^{i-j-1}\) for \(i>j\), \(C_{ij}=1\) for \(j=i+1\), and \(C_{ij}=0\) otherwise. For \(i>j\), the vertices between \(j\) and \(i\) can go in either path; all other placements are forced. If \(i<j\), the intervening vertices make the two paths impossible unless there are none. The off-diagonal zero counts in row and column at forward rank \(i\), numbered from 1, are \((\max(0,n-i-1),\max(0,i-2))\). These pairs give distinct ranks for \(n\ge3\).

Moreover no nontransitive spine of order \(n\ge4\) can mimic even the sum of these matrix entries. Write \(b=b_2\) for the two-passage count including empty passages and \(H=b_1\). Their difference \(b-2H\) sums the entries of \(C\). In the [odd-cycle packing formula](https://github.com/eliottcassidy2000/math/commit/c9065c98), a nonempty packing with \(s\) unused vertices and \(c\) directed odd cycles contributes \(2^c(2^{s+c}-2)\) to this difference. All these terms are nonnegative, and a single directed triangle contributes strictly positively when \(n\ge4\). Every nontransitive tournament contains such a triangle. The transitive value is therefore exactly the minimum \(2^n-2\), and it is attained only by transitive spines. At order three the row formula above distinguishes the transitive tournament from the directed cycle (whose matrix has off-diagonal entries only 0 and 2).

## Exact small-order census

| Order | Spine isomorphism classes | Collisions between classes | Classes with extra matrix symmetries |
|---:|---:|---:|---:|
| 2 | 1 | 0 | 1 |
| 3 | 2 | 0 | 0 |
| 4 | 4 | 0 | 0 |
| 5 | 12 | 0 | 0 |
| 6 | 56 | 0 | 0 |
| 7 | 456 | 0 | 0 |
| 8 | 6880 | 0 | 0 |

Every isomorphism class is built by adding a vertex with each possible contact word to all representatives at the preceding order. The canonicalizer first partitions vertices by multisets of ordered row/column entry pairs, then takes the minimum string over all permutations within the ordered partition. The number of orders giving the minimum is precisely the automorphism count. Every tournament automorphism preserves its cover counts, so equality of group orders rules out extra label symmetries. Together with absence of collisions between classes this proves labeled injectivity, not just reconstruction up to an unknown relabeling.

The replay below uses endpoint subset dynamic programming for \(C\). Its canonicity reduction is independent of endpoint counts.

```js
function matrix(a){
 const n=a.length,N=1<<n,s=new Int32Array(N*n),p=new Int32Array(N*n),c=new Int32Array(n*n);
 for(let U=1;U<N;U++)for(let i=0;i<n;i++)if(U>>i&1){let V=U^(1<<i),x=V?0:1,y=x;
  for(let j=0;j<n;j++)if(V>>j&1){if(a[j]>>i&1)x+=p[V*n+j];if(a[i]>>j&1)y+=s[V*n+j];}
  p[U*n+i]=x;s[U*n+i]=y;
 }
 for(let U=1;U<N-1;U++)for(let i=0;i<n;i++)if(U>>i&1)for(let j=0;j<n;j++)if((N-1-U)>>j&1)c[i*n+j]+=p[U*n+i]*s[(N-1-U)*n+j];
 return c;
}
function canon(n,value){
 const groups=new Map();
 for(let i=0;i<n;i++){
  const sig=Array.from({length:n},(_,j)=>i===j?"":value(i,j)+":"+value(j,i)).sort().join(";");
  if(!groups.has(sig))groups.set(sig,[]);
  groups.get(sig).push(i);
 }
 const slots=[...groups.keys()].sort().map(key=>groups.get(key)),order=slots.flat(),bounds=slots.flatMap(g=>g.map((_,k)=>g.length-k)); 
 let key=null,count=0;
 function visit(pos){
  if(pos===n){let x=[];for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j)x.push(value(order[i],order[j]));
   let str=x.join(",");if(key===null||str<key){key=str;count=1;}else if(str===key)count++;return;}
  for(let k=pos;k<pos+bounds[pos];k++){[order[pos],order[k]]=[order[k],order[pos]];visit(pos+1);[order[pos],order[k]]=[order[k],order[pos]];}
 }
 visit(0);return [key,count];
}
let prev=[[0]],out=[];
for(let n=2;n<=8;n++){
 const ts=new Map();
 for(const a of prev)for(let d=0;d<(1<<(n-1));d++){
  const b=a.map((m,i)=>m|((d>>i&1)<<(n-1)));b.push(((1<<(n-1))-1)^d);
  const [key,aut]=canon(n,(i,j)=>b[i]>>j&1);
  if(!ts.has(key))ts.set(key,[b,aut]);
 }
 const seen=new Map();let collision=0,extraaut=0,ex=null,nonlocal=null;
 for(const [a,aut] of ts.values()){
  const c=matrix(a),[key,caut]=canon(n,(i,j)=>c[i*n+j]);
  if(seen.has(key)){collision++;ex??=[seen.get(key),a];}
  seen.set(key,a);
  if(caut!==aut)extraaut++;
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)if((a[i]>>j&1)&&c[i*n+j]<c[j*n+i])nonlocal??=[a,i,j,c[i*n+j],c[j*n+i]];
 }
 out.push({n,classes:ts.size,collision,extraaut,ex,nonlocal});
 prev=[...ts.values()].map(v=>v[0]);
}
console.log(out);
if (String(out.map(x=>x.classes)) !== '1,2,4,12,56,456,6880' || out.some(x=>x.collision || x.extraaut !== (x.n===2 ? 1 : 0))) throw new Error('unexpected reconstruction census');
```
