# Local obstruction to a 53-lane extension around the protected 54

[Fermat's fixed-extension result](https://github.com/eliottcassidy2000/math/blob/03e506900366b8f642f25e9299bdf5b454d0729d/research/fermat_pascal_paired_erasure_extension_51_to_54_20261214.md) certifies 35 payments after any one loss using 54 lanes, retaining the original 35. I checked every meet-closed way to obtain 53 lanes while retaining those original 35 and removing **at most three** lanes from the additional 19. Removals may be followed by newly selected lanes outside the original 54.

The exact counts by the number removed and added are:

| Removed | Added | Meet-closed candidates |
|---:|---:|---:|
| 1 | 0 | 8 |
| 2 | 1 | 660 |
| 3 | 2 | 20,810 |

The greatest assured post-erasure weight over all these candidates is **33**. Thus within this neighborhood, a 53-lane fixed extension cannot protect 35 payments; either more old extension lanes must move or the new design must break meet closure. This does **not** tighten the unrestricted 51–54 bracket.

## Exhaustive reduction

With retained set R, all missing pairwise meets in R must be newly added. Reject if that mandatory set is too large or includes an address from the original 54 already designated removed. A possible new address x must also supply its pairwise meets with R. For two additions, after removing x itself from the mandatory list, this leaves at most one other required address. Filter the second address using that requirement in both directions; finally test the mutual meet. Those pair checks are exactly meet closure, and every layout has a unique removed set and unordered added set.

For a meet-closed readset, every Pascal dictionary column restricted to these rows is either zero or identical to the column at its maximal read submask. Triangular inversion therefore yields the exact minimum compatible output weight, and inverse columns compute the two possible parity assignments under every one erased read. The following replay regenerates Fermat's chart and certifier, then runs only the new local exchange census.

```js
const N=8192,L=512,B=8,h=N/L-1,p=[],s=new Uint8Array(110000);
for(let x=2;p.length<N+3;x++)if(!s[x]){p.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
const b=p.map(x=>((x-1)>>1)&1),lane=new Uint8Array(L);
for(let v=0;v<L;v++) for(let q=h;;q=(q-1)&h){lane[v]^=b[N-q*L-v];if(q===0)break;}
let row=lane.slice();for(let j=1;j<L;j*=2) for(let u=0;u<L;u++)if(u&j)row[u]^=row[u^j];


const S=40,T=208,Q=[40,56,104,120,168,184,248,41,57,185,249,42,58,106,122,170,186,250,187,251,252,253,254,255,296,312,504,313,505,506,507,508,509,510,511], need=35;

const sub=(a,b)=>(a&b)===a;
function cert(J){
 const A=[...J].sort((a,b)=>a-b),n=A.length,req=A.map((a,i)=>{let v=0n;for(let j=0;j<i;j++)if(sub(A[j],a))v|=1n<<BigInt(j);return v;});
 const parity=(x)=>{let t=0;for(;x;x&=x-1n)t^=1;return t;};
 const weight=(x)=>{let t=0;for(;x;x&=x-1n)t++;return t;};
 let v=0n;
 for(let i=0;i<n;i++)if(lane[A[i]]^parity(v&req[i]))v|=1n<<BigInt(i);
 const w=weight(v),cols=[];
 for(let j=0;j<n;j++){let a=1n<<BigInt(j);for(let i=j+1;i<n;i++)if(parity(a&req[i]))a|=1n<<BigInt(i);cols.push(Math.min(w,weight(v^a)));}
 const mn=Math.min(...cols),loss=cols.reduce((x,t)=>x+Math.max(0,35-t)**2,0);return {mn,w,loss};
}

const t=[360,232,8,10,72,297,9,73,105,361,76,108,362,376,378,74,78,236,121];
const A=[...Q,...t],AJ=new Set(A);
if(p[N]!==84047||AJ.size!==54||!A.every(x=>A.every(y=>AJ.has(x&y))))throw Error("shape");
let counts=[],best=0,winner=null;
function test(C){
 let r=cert(C);counts[counts.length-1]++;
 if(r.mn>best){best=r.mn;winner=C.filter(x=>!Q.includes(x));}
}
for(let d=1;d<=3;d++){
 counts.push(0);
 function remove(i,removed){
  if(removed.length<d){
   for(let j=i;j<t.length;j++)remove(j+1,removed.concat(t[j]));
   return;
  }
  const R=A.filter(x=>!removed.includes(x)), J=new Set(R), misses=new Set(), add=d-1;
  for(let u=0;u<R.length&&misses.size<=add;u++)for(let v=0;v<u&&misses.size<=add;v++)
   if(!J.has(R[u]&R[v]))misses.add(R[u]&R[v]);
  if(misses.size>add||[...misses].some(w=>AJ.has(w)))return;
  if(!add){test(R);return;}
  const avail=[],needOf=new Map;
  for(let x=0;x<L;x++)if(!AJ.has(x)){
   const need=new Set(misses);need.delete(x);
   for(const y of R)if(!J.has(x&y)&&(x&y)!==x)need.add(x&y);
   if(need.size<=add-1&&[...need].every(w=>!AJ.has(w))){
    avail.push(x);needOf.set(x,need.size?[...need][0]:-1);
   }
  }
  if(add===1){for(const x of avail)test(R.concat(x));return;}
  for(const x of avail){
   const q=needOf.get(x),ys=q===-1?avail:(needOf.has(q)?[q]:[]);
   for(const y of ys){
    if(y<=x||(needOf.get(y)!==-1&&needOf.get(y)!==x))continue;
    const z=x&y;if(z!==x&&z!==y&&!J.has(z))continue;
    test(R.concat(x,y));
   }
  }
 }
 remove(0,[]);
}
if(counts.join()!=="8,660,20810"||best!==33)throw Error([counts,best]);
console.log({counts,best,winner});
```
