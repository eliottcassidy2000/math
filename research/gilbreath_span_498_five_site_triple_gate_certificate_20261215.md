# The 154 span-498 bridges have a unique five-site certificate each

In the [full triple closure](https://github.com/eliottcassidy2000/math/blob/9da898f637e9c48c726105b7de2331c3130c596f/research/gilbreath-span-498-full-triple-closure.md), freeze all blocker coordinates except the three changed by a bridge. A *site certificate* is a subset of sites that contains at least two uncovered sites at each of the six proper mixtures of the two endpoint assignments. Such a certificate rules out splitting that particular bridge into smaller moves using just its endpoint residues. This is the marked version of [joint switch legality](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/joint-switch-legality/README.md), not a prime occurrence test.

Every crossing changes blockers A=47, B=97, C=113 and ends at hole half-offset 151. All **154** crossings have a **unique minimum certificate of five sites**. Three sites are shared by every certificate: **79, 151, 220**. For the 64 crossings whose source hole is 79, append 10 and the unique site x handed from C to B. For the other 90 append 123 and the source hole x.

| Common sites plus | Bridges | Source hole |
| --- | ---: | ---: |
| 10, 43 | 26 | 79 |
| 10, 154 | 12 | 79 |
| 10, 175 | 26 | 79 |
| 123, 43 | 26 | 43 |
| 123, 58 | 26 | 58 |
| 123, 154 | 12 | 154 |
| 123, 175 | 26 | 175 |

The source-to-target owner marks at 10,151,220 are A→C, A→none, B→A. For h=79, site 123 is B→C outside the minimum certificate, and x is C→B inside it. This gives the directed triangle A→C→B→A. For the other 90 bridges, site 123 is B→C and the source hole h has none→B. The unique-to-unique handoff graph in those 90 bridges is **not strongly connected**: A and C form a two-cycle, while B passes sites to both and has no incoming handoff edge. Counting holes, not just cycles, is what certifies those bridges.

## Why five is exact

For each bridge use a three-bit mask, with weights A=1, B=2, C=4, recording which endpoint residues have been changed. For h=79 the full proper-mask hole counts in order 1,…,6 are 2,3,3,2,2,2; for h≠79 they are 3,2,3,2,2,2. The union of the hole pairs from masks with exactly two holes is exactly the five marked sites above. Every certificate must include those pairs. And that very union meets every remaining mask in at least two holes, proving both optimality and uniqueness without a subset search.

Independent of the endpoint classification, to verify just these local certificate statements, append the following after the published closure replay. It checks unrestricted coverage at the six mixtures rather than reusing the bridge generator's residual counts.

```js
const J=[47,97,113].map(p=>P.indexOf(p)), census={};
const sk=s=>[...s].sort((a,b)=>a-b).join(",");
const vec=s=>Array.from(s,c=>c.charCodeAt(0));
const holes=a=>U.filter(x=>!P.some((p,k)=>x%p===a[k]));
for(let i=0;i<states.length;i++)for(const [t,w] of rows[i][3]){
 if(old.has(t))continue;
 const a=vec(q[i]), b=vec(t), [h]=holes(a);
 if(w!==151||P.some((_,k)=>(a[k]!==b[k])!==J.includes(k)))throw Error("crossing");
 const mid=[];
 for(let mask=1;mask<7;mask++){
  const c=a.slice();
  J.forEach((k,l)=>{if((mask>>l)&1)c[k]=b[k]});
  mid.push(holes(c));
 }
 const mark=new Set(mid.filter(z=>z.length===2).flat());
 const f=h===79?10:123;
 const x=[...mark].find(z=>![79,151,220,f].includes(z));
 if(sk(mark)!==sk([79,151,220,f,x]) || ![43,58,154,175].includes(x)
    ||(h!==79&&x!==h)||(h===79&&!(x%113===a[J[2]]&&x%97===b[J[1]]))
    ||mid.some(z=>z.filter(y=>mark.has(y)).length<2))throw Error("certificate");
 const shape=mid.map(z=>z.length).join(",");
 if(shape!==(h===79?"2,3,3,2,2,2":"3,2,3,2,2,2"))throw Error("shape");
 // Independently read uniquely transferred owners, excluding any frozen cover.
 const fixed=U.filter(x=>!P.some((p,k)=>!J.includes(k)&&x%p===a[k]));
 const only=(z,x)=>J.filter(k=>x%P[k]===z[k]);
 const arrows=new Set();
 for(const x of fixed){
  const u=only(a,x), v=only(b,x);
  if(u.length===1&&v.length===1)arrows.add(P[u[0]]+">"+P[v[0]]);
 }
 const want=h===79?["47>113","97>47","97>113","113>97"]:
                    ["47>113","97>47","97>113","113>47"];
 if([...arrows].sort().join()!==want.sort().join())throw Error("handoff");
 census[h]=(census[h]||0)+1;
}
if(JSON.stringify(census)!=='{"43":26,"58":26,"79":64,"154":12,"175":26}')throw Error("census");
```

These are certificates for endpoint mixtures in one exhausted finite residue graph. They do not give a bound on the depth of the actual prime difference table.
