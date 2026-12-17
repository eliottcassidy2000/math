# Height 1 versus 5 survives every fixed residue precision at the first odd apex

The [first odd signed-bit identity](https://github.com/eliottcassidy2000/math/blob/a88434c218042710b7f436bcf55caaf9a5beb92a/research/littlewood-gilbreath-dyadic-first-odd-apex-signed-bit.md) determines the apex modulo four. The missing information is not repaired by keeping all comparisons along the odd boundary or by making the input residue precision arbitrarily fine.

## A span-50 pair on genuine consecutive primes

| Prime window | Half-offsets | Normalized left heights | Odd-boundary comparison bits |
|---|---|---|---|
| 26489, 26497, 26501, 26513, 26539 | 0,4,6,12,25 | 4,2,2,**1** | 0,0,0,0 |
| 322409, 322417, 322429, 322433, 322459 | 0,4,10,12,25 | 4,2,2,**5** | 0,0,0,0 |

The starting primes agree in every coordinate modulo eight. The full earlier left histories, span and entire odd-boundary comparison words agree. At depth four this is least possible actual span with these promises: the finite half-offset search through span 25 filters only by necessary admissibility mod 3 and 5 and finds the unique collision key at 25. Starts 3 and 5 have an odd depth-one normalized entry and are irrelevant. All values and skipped numbers in the two shown finite windows are checked by trial division.

## Arbitrary precision: same exact prior heights, same entire sign word

For an arbitrary positive integer m, take u=210m, a=2u, and S=4a+4u−3. Use the two increasing half-offset tapes

```
P = (0, a, 2a+u, 3a+2u−2, S)
Q = (0, a, 2a−u, 3a−2,    S).
```

They are coordinatewise congruent mod m and have the same span exactly. To see the difference without iterating examples, their first-row interior gaps are a, a±u, c, d, with c=a+u−2 and d=S−(2a+(±u)+c). The left heights at depths one through three are a,u,u−2 in both cases. The rightmost second-row value is d−c, positive; the rightmost third-row value is d−c−|c−(a±u)|, also positive. In both cases the odd member is strictly larger at every mixed gate, so every comparison bit is zero. Subtracting the shared depth-three left height u−2 gives 1 for P and 5 for Q. All earlier left heights are even.

This defeat of a fixed observer is compatible with every finite prime wheel: the union of the seven possible raw offsets 2P ∪ 2Q misses a residue at each prime. At 2 they are all even; at 3, 5 and 7 use a=u=0 to reduce the undoubled offsets to 0,−2,−3; at primes at least 11 there are at most seven occupied residues. Thus a common start residue exists on any prescribed finite wheel. The [pinned Dickson construction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dickson-consecutive-prime-packet-crt-guards.md) can then guard the remaining holes of each template separately with fresh, sufficiently large primes. Conditional on Dickson, both template types occur infinitely often as consecutive-prime windows in that same prescribed wheel class, at different starts. The arbitrary-precision statement is otherwise about admissible tapes; the explicit span-50 pair above is unconditional. Neither assertion supplies a prime-2 boundary counterexample.

## Replay

```js
console.log((()=>{
function trace(v){let row=v.slice(),left=[],flags=[];
  while(row.length>1){const next=[];for(let i=0;i+1<row.length;i++){const a=row[i],b=row[i+1];next.push(Math.abs(a-b));if((a-b)&1){const even=(a&1)?b:a,odd=(a&1)?a:b;flags.push(+(even>odd));}}row=next;left.push(row[0]);}
 return {left,flags};
}
const minPrime=(n)=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true};
function packet(p){const q=[];for(let n=p;q.length<5;n++)if(minPrime(n))q.push(n);return q;}
const key=(a,L)=>[a.at(-1),a.map(x=>x%4).join(""),L.slice(0,-1).join(",")].join("/");
const verify=(a,t)=>{if(t.left.slice(0,-1).some(a=>a&1)||![1,3].includes(t.left.at(-1)))return false;return true;};
function countSpan(l){
 const boxes=new Map();let eligible=0,collisions=0;
 for(let a=1;a<l;a++)for(let b=a+1;b<l;b++)for(let c=b+1;c<l;c++){
   const v=[0,a,b,c,l];if([3,5].some(p=>new Set(v.map(x=>2*x%p)).size===p))continue;
   const t=trace(v);if(!verify(v,t))continue;
   eligible++;const k=key(v,t.left),old=boxes.get(k)||0,h=t.left.at(-1)===1?1:2;
   if((old|h)===3&&old!==3)collisions++;
   boxes.set(k,old|h);
 }
 return [l,eligible,collisions];
}
const windows=[26489,322409].map(packet);
const R=windows.map(z=>trace(z.map(x=>(x-z[0])/2)));
if(R.map(t=>t.left.join()).join(":")!=="4,2,2,1:4,2,2,5"||R.some(t=>t.flags.join()!=="0,0,0,0"))throw R;
if(windows[0].map(p=>p%8).join()!==windows[1].map(p=>p%8).join())throw windows;
const counts=[];
for(let s=7;s<=25;s+=2){const M=new Map();let n=0;
 for(let a=2;a<s;a+=2)for(let b=a+2;b<s;b+=2)for(let c=b+2;c<s;c+=2){
  const x=[0,a,b,c,s];if([3,5].some(p=>new Set(x.map(y=>y%p)).size===p))continue;
  const t=trace(x),y=t.left[3];if(y!==1&&y!==5)continue;
  const k=[...x.map(y=>y%4),...t.left.slice(0,3),...t.flags].join(),v=y===1?1:2;
  const q=M.get(k)||0;if((v|q)===3&&q!==3)n++;M.set(k,v|q);
 }counts.push(n);
}
if(counts.slice(0,-1).some(Boolean)||!counts.at(-1))throw counts;
for(let m=1;m<=100;m++){const u=210*m,a=2*u,S=4*a+4*u-3;
 const P=[0,a,2*a+u,3*a+2*u-2,S],Q=[0,a,2*a-u,3*a-2,S];
 for(const p of [2,3,5,7])if(new Set(P.concat(Q).map(x=>2*x%p)).size===p)throw p;
 if(trace(P).left.join()!==[a,u,u-2,1].join()||trace(Q).left.join()!==[a,u,u-2,5].join()||trace(P).flags.join()!=="0,0,0,0"||trace(Q).flags.join()!=="0,0,0,0"||P.some((x,i)=>(x-Q[i])%m))throw m;
}
return {windows,R,counts};
})());
```
