# Shortest depth-2/4 bridge subdivisions are partition matroids

Greedy insertion fails for [general bridges](https://github.com/eliottcassidy2000/math/blob/2afc4a22f468abadc61e8f42bfcc6f59d4ae9f3f/research/ramanujan-gilbreath-shortest-nonpure-bridge-width-six.md). It succeeds for every minimum-span depth-2/4 bridge for s>=14. The [forced shared-zero theorem](https://github.com/eliottcassidy2000/math/blob/9b867db7c8881d1317ad2333a179b05414e611b4/research/gilbreath-depth-two-four-exact-span-and-shared-zero.md) ensures the compressed search covers all minimizers.

On the individually admissible sites, every subset is admissible except in the three phases of the [physical-minimizer count](https://github.com/eliottcassidy2000/math/blob/32fd59121032a940cc4ec38016b957587771c4fc/research/gilbreath-depth-two-four-physical-minimizers-period-sixty.md). In each exceptional bridge there is exactly one forbidden pair, always vetoed by prime 11:

| s mod 60 | Half-length | Orientation | Forbidden pair of half-gap offsets |
|---:|---:|---:|---:|
| 2 or 22 | 12 | Larger third gap first | 3 and 7 |
| 2 or 22 | 12 | Smaller third gap first | 7 and 10 |
| 15 | 9 | Smaller third gap first | 2 and 5 |

Length-12 individual sets are {3,6,7,10} in phase 2 mod 12 and {1,3,6,7,10} in phase 10 mod 12. Length 9 has {2,5,6}. All other individually legal sites are free. Thus these bridge families are partition matroids, with at most one capacity-one pair. The subdivision enumerator is (1+z)^v for v free choices, or (1+2z)(1+z)^(v-2) in the exceptional case. Positive weights can be optimized by choosing the heavier member of the conflicting pair; unrestricted bridge families need not have this property. No prime occurrence is claimed.

Prepend `test` from the [compressed span replay](https://github.com/eliottcassidy2000/math/blob/b19c072dbc154223c60513146149f6f36895b9da/research/gilbreath-two-four-shared-middle-zero-exact-span.md). Prefix residues through 13 have period 60; including 17 raises the verification period to 120. The replay confirms all surviving subsets contain at most 17 sites, so higher primes cannot veto them.

```js
function faces(s){
 const [best,O]=test(s,54),r=1n<<BigInt(s-1),rows=[];
 for(const [a,k,e,ord,g] of O){if(g<=1)continue;
  const w=BigInt(a), b=w+r/2n+BigInt(k),E=BigInt(e);
  let A=[w,b,b+3n*r,b,E], B=[w,b,b+r,b+2n*r,E];
  if(ord)[A,B]=[B,A];
  const P=[0n];for(const d of [...A,BigInt(g),...B])P.push(P.at(-1)+d);
  const fail=(S,p)=>new Set([...P,...S.map(x=>P[5]+BigInt(x))].map(x=>x%p)).size===Number(p);
  const ps=[3n,5n,7n,11n,13n],ad=S=>ps.every(p=>!fail(S,p));
  const V=Array.from({length:g-1},(_,i)=>i+1).filter(x=>ad([x]));
  let min=[];
  for(let m=0;m<1<<V.length;m++){
   const J=V.filter((_,i)=>m>>i&1);
   if(ad(J)){if(J.length+P.length>17||fail(J,17n))throw Error("higher sieve");}
   else if(!min.some(([t])=>(t&m)===t))min.push([m,J,ps.filter(p=>fail(J,p)).map(String)]);
  }
  if(min.length>1||min.some(([m,J,ps])=>J.length!==2||ps.join()!=="11"))throw Error("nonmatroid");
  rows.push([g,ord,V,min.map(x=>x[1])]);
 }
 return rows;
}
for(let s=14;s<134;s++){
 const F=faces(s);
 if(JSON.stringify(F)!==JSON.stringify(faces(14+(s-14)%60)))throw Error("period");
 for(const [g,ord,V,J] of F){
  const p=s%60;
  const want=(p===2||p===22)&&g===12?[ord?[7,10]:[3,7]]:
     p===15&&g===9?[[2,5]]:[];
  if(JSON.stringify(J)!==JSON.stringify(want))throw Error("circuit "+s);
 }
}
```
