# Row 73: the six- and seven-digit report frontiers for every distance

On the finite eight-row Gilbreath panel, hold the source residues and early wall-startup certificate fixed. For minimum report distance d≥1, let N₂(k,d) be the shortest length of a binary linear code of dimension k and distance at least d. The exact linear report cost is:

| Physical input budget | Least reports |
|---|---|
| At most five individual digits | impossible |
| Six individual digits | **N₂(6,d)** |
| Seven or more individual digits | **N₂(5,d)** |
| At most five whole integer cells | impossible |
| Six or more whole integer cells | **N₂(5,d)** |

Thus **at every distance**, attaining the shortest possible transmission length takes at least seven digit reads, or six full-cell reads. This is about errors and erasures of the transmitted reports with their physical inputs exact; it is not a statement about noise on the physical reads themselves.

## Six digits really do suffice for a longer packet

Read the 8's digit at (113,1) and (153,1), plus the 2's digit at (491,79), (4265,78), (4448,78), and (6858,73), using (append,depth) coordinates. Reading these six bits literally passes the full-panel reset scan. Encoding the six bits by a binary linear dimension-six code then gives any distance d without more reads.

To see why the dimension-six length is necessary on *any* viable six-digit support, use the [nine early splices and four independent late splices](https://github.com/eliottcassidy2000/math/blob/125a4a2a87e2a33c4330072770b099be645a85a7/research/riemann-gilbreath-row73-five-reports-seven-bits-six-cells.md). At least one digit must fall in each late interval and at least two fall in the early interval. Under the six-digit budget this uses exactly one per late interval and two early. A viable early pair must see a nonzero pattern on every witness. It must see **all three** nonzero patterns: if only one or two occurred, a single XOR on the two digits would see them all, contrary to the verified nine-splice obstruction. Since late splices are independent and may be appended in any combination, all 63 nonzero patterns of six bits are forbidden. That is exactly the binary dimension-six linear code condition.

For seven digits or six whole cells, the five independent splices give the dimension-five lower bound, and the five clean reports on seven digits in six cells give the matching encoder input. The previous nine witnesses show no one early cell can see every witness, so five whole-cell reads cannot work even with more transmissions. The [dimension-five formula](https://github.com/eliottcassidy2000/math/blob/61b47a9dbc8e240cc1f8e50014b5cd0c25398303/research/gilbreath-row73-all-noisy-report-distances.md) applies unchanged.

## The two code lengths are strictly different

The dimension-six Griesmer bound is the dimension-five sum plus ceil(d/32), so the strict inequality holds immediately except possibly at d=3,4,5,6, where dimension five costs one above its bound. At d=3, a length-nine dimension-six code would need 64×10 disjoint radius-one positions inside 512 possibilities. At d=5, a putative length-13 dimension-six code must have a minimum-weight-five word (distance six violates the Griesmer bound). Deleting the support of that word gives a dimension-five length-eight residual of distance at least three, again violating sphere packing, since 32×9>256. Puncturing proves the corresponding even cases. Thus even a different six-digit support cannot attain the minimum number of transmitted reports at any noise level.

For uniform nonlinear reports on a viable six-digit support, the same 63 patterns make the complete graph on 64 inputs, so the cost is the shortest binary code of size 64 and distance d (without linearity). No nonlinear minimum over larger supports is claimed here.

## Replay of the six-digit bank

```js
function panel(){
 const p=[], s=new Uint8Array(90000);
 for(let k=2;p.length<8194;k++)if(!s[k]){p.push(k);for(let i=k*k;i<s.length;i+=k)s[i]=1;}
 return p.slice(2).map((q,i)=>(q-p[i+1])/2);
}
const A=panel();const depth=83;
const di=(v,u)=>{let d=[u];for(let i=0;i<Math.min(v.length,depth);i++)d.push(Math.abs(d[i]-v[i]));return d;};
const T=[[]];for(const u of A)T.push(di(T.at(-1),u));
const code=d=>String.fromCharCode(...d);



function scan(C,early,late){
 const E=new Map();for(const [n,j,b] of early){if(!E.has(n))E.set(n,[]);E.get(n).push([j,b]);}
 const L=new Map();for(const [n,j,b] of late){if(!L.has(n))L.set(n,[]);L.get(n).push([j,b]);}
 const end=Math.max(0,...E.keys());let S=[{d:[],p:0,h:0}],seen=0;
 for(let n=1;n<=8192;n++){
   const a=T[n],Q=new Map();
   for(const s of S)for(let u=a[0]%8||8;u<=36;u+=8){
     const f=di(s.d,u);
     if(f.some((z,j)=>j>0&&j<=C&&j!==n-1&&((z^a[j])&7)))continue;
     if((L.get(n)??[]).some(([j,b])=>(f[j]^a[j])&(1<<b)))continue;
     let p=s.p;for(const [j,b] of E.get(n)??[])p^=((f[j]^a[j])>>b)&1;
     if(n===end&&p)continue;
     let h=s.h;
     for(let r=73;r<=76;r++)if(r<n-1&&f[r]>1)h|=1<<(r-73);
     const k=code(f)+"|"+p,o=Q.get(k);if(o)o.h|=h;else Q.set(k,{d:f,p,h});
     seen|=h;
   }
   S=[...Q.values()];if(!S.length)throw Error("actual tape lost");
 }
 const decode=h=>[73,74,75,76].filter((r,i)=>h&(1<<i));
 return {seen:decode(seen),alive:decode(S.reduce((q,s)=>q|s.h,0))};
}


const six=[[113,1,3],[153,1,3],[491,79,1],[4265,78,1],[4448,78,1],[6858,73,1]];
if(scan(8,[],six).alive.includes(73))throw Error("six-bit bank failed");
```
