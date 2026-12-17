# The last distinct address can be binary, even at seven bits

[Heaviside's distinct-address feedback theorem](https://github.com/eliottcassidy2000/math/blob/eaa9bc94042869e818ac8ec9045962560252e016/research/gilbreath-mask-adaptive-three-reads-with-distinct-addresses.md) gives the first attainable common modulus Q for three reports correcting one wrong report. Allow different moduli for the three reports, with the first at Q, the second at most Q, and all three addresses distinct on a branch. The exact smallest cap on the **third** modulus is:

| Width | First modulus Q | Minimum third modulus cap |
|---:|---:|---:|
| 3 | 13 | 3 |
| 4 | 17 | 7 |
| 5 | 67 | 2 |
| 6 | 223 | 2 |
| 7 | 431 | 2 |

A cap means the protocol is free to pick a smaller modulus after seeing the earlier results. It may stop early if it already knows the mask. This is a branch-wise cap; it does not make the first or second alphabet binary.

## Why widths five through seven end with one binary symbol

At width five, the full rows at the last two addresses 18,19 are globally injective mod 67, leaving 17 unused. At six, the rows at 21,22 are injective mod 223, leaving 23 unused. At seven, use 25,26 modulo 431, leaving 27 unused. Every factor of the unused row is even and nonclipped, so any one guarded bit is read perfectly modulo two. An outside-image result spends the lie and leaves the other injective report honest. Two inside-image results either agree, in which case the answer is known, or leave two decoded candidates, each having spent the lie. A single differing bit then settles the choice. Modulus two is minimal because modulus one supplies no information and two reports cannot correct a lie.

At width three the easy pair of full injective rows leaves an odd-factor address, so the same mod-two argument breaks. At width four there is only one full injective row at the optimum first modulus. These two exceptional rows of the table require actual decision tests.

## Exact lower and upper checks for widths three and four

The first row must be globally injective and so is a full guard at one of the three nonclipped addresses. Along every inside-image first branch at mask x the second row must have a singleton fiber at x, hence also a full guard at one of the three addresses. The reason: if another mask shares that fiber, it can spend its only lie on the first report, while x can still mimic it on the third. On any second reply different from x's value the candidate set is {x} together with the second fiber. All have spent the lie. Thus some third partition at a third address must be injective there. This gives the *lower check*, without imposing any condition on outside-image first replies.

For the *upper check* we also handle the outside-image first result: every mask has then spent its lie, so choose a second row all of whose fibers admit a distinct final injective query. Restricting that second query to full guards suffices for the witnesses. At width three use first address 9 and on the outside-image branch ask full row 11 mod 5. At width four use first address 15 and on the outside-image branch ask full row 14 mod 8. The decisions on the other branches are obtained by the finite tests below, which include false replies outside the second row's image.

```js
function make(k,q,s){let v=Array(1<<k).fill(1),f=Array.from({length:q},()=>[]);for(let x=1;x<v.length;x++){let b=x&-x,j=31-Math.clz32(b);v[x]=v[x^b]*Math.max(1,s+1-4*j)%q;}v.forEach((z,i)=>f[z].push(i));return {q,s,v,f}}
function calc(k,Q,B,ignoreOutside=false){
 const end=4*k, N=1<<k, full=[];
 for(let q=2;q<=Q;q++)for(let s=end-3;s<end;s++)full.push(make(k,q,s));
 let tests=Array.from({length:end},()=>[]);
 for(let q=2;q<=B;q++)for(let s=0;s<end;s++){const r=make(k,q,s);for(let G=1;G<N;G++){let a=r.v.map((_,x)=>r.v[x&G]);if(new Set(a).size>1)tests[s].push(a);}}
 const mem=new Map(),one=(a,b,X)=>{if(X.length<=1)return true;if(X.length>B)return false;
 const id=[Math.min(a,b),Math.max(a,b),...X.slice().sort((x,y)=>x-y)].join();if(mem.has(id))return mem.get(id);
 let can=tests.some((T,s)=>s!==a&&s!==b&&T.some(v=>new Set(X.map(x=>v[x])).size===X.length));mem.set(id,can);return can;};
 for(let a=end-3;a<end;a++){
  if(make(k,Q,a).f.filter(F=>F.length).length!==N)continue;
  let good=Array.from({length:N},(_,x)=>full.find(r=>r.s!==a&&r.f[r.v[x]].length===1&&r.f.every(F=>F.includes(x)||one(a,r.s,[x,...F]))));
  if(!good.every(Boolean))continue;
  const out=full.find(r=>r.s!==a&&r.f.every(F=>one(a,r.s,F)));
  if(out||ignoreOutside)return {a,cleanMax:Math.max(...good.map(r=>r.q)),outside:out?[out.s,out.q]:null};
 }
}
for(const [k,Q,B] of [[3,13,3],[4,17,7]]){
 if(calc(k,Q,B-1,true))throw Error('smaller last alphabet');
 if(!calc(k,Q,B))throw Error('missing upper certificate');
}
for(const [k,Q,a,b] of [[5,67,18,19],[6,223,21,22],[7,431,25,26]]){
 for(const s of [a,b])if(make(k,Q,s).f.filter(x=>x.length).length!==(1<<k))
   throw Error('needed injective row');
}
```

This is the [fixed-clique versus feedback](https://github.com/eliottcassidy2000/abstract-structures/blob/7c53df23ef205b6f4f0a14063c38b868eebbcae2/abstract-concepts/fixed-pair-cliques-versus-fault-state-feedback.md) distinction at the level of alphabet size: early rows can read the whole register while the last only needs to resolve a named disagreement. It is not a bound on occurrence of masks at the Gilbreath wall.
