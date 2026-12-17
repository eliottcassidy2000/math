# Width-thirteen four-grams: the full bank of trigram five-wheel bits is blind

The [width-ten result](https://github.com/eliottcassidy2000/math/blob/78e000a173413183c26a9bcb452fa08f3fc3337d/research/heraclitus-gilbreath-sharp-width-ten-one-bit-five-wheel.md) reads the bit [half-gap mod 5 ∈ {1,2}] for the first-failure depth. It cannot be extended to width thirteen with four-grams, even by reading that bit at **all thirteen positions**. The reason is visible in the [existing sharp four-gram witness](https://github.com/eliottcassidy2000/math/blob/9571c5c540814d028e2030307e8c0887d5bd149b/research/gilbreath-fourgram-sharp-all-prime-admissible-width-thirteen.md): the only exchange is 6↔12, and 1 and 2 are on the same side of the bit. The full residue transcripts modulo 2, 3 and 6 also agree. This is a negative result about these probes, not about all possible one-bit probes or actual prime gaps.

## Exact terminal family on these two twelve-gap carriers

Append the same positive integer c to both rows:

    A: 1 2 4 8 6 12 12  6 12 12 12 6 c
    B: 1 2 4 8 6 12 12 12  6 12 12 6 c

The pinned ends and directed four-gram inventories agree for every c, because the two swaps give the same multiset of windows inside the carrier; the newly added ending window is common. Directly folding both length-twelve prefixes gives leading one at every depth through 11. Their bottom-extension right-edge lists are respectively

    A: (6,6,6,6,0,0,0,6,2,2,0,1)
    B: (6,6,6,0,6,6,6,6,2,2,0,1).

Pull the condition “final value 1” backwards through the absolute differences. At an edge entry y each allowable next value x is replaced by the nonnegative members of {y+x,y−x}. Starting from {1} yields all positive even c≤36 for A and all positive even c≤48 for B. Thus a mismatch is only possible at 38,40,42,44,46,48, always depth 12 for A versus no failure by the end for B. This calculation is exhaustive in c, not a height scan.

The common half-offset union before the append is

    {0,1,3,7,15,21,33,45,51,57,63,75,87,93}.

The append adds only 93+c, so every odd prime ≥17 is automatic. The restrictions for common starts are c≠2 mod 3, c≠1 mod 5, c≠1 mod 11 and c≠2 mod 13; mod 7 there are at least two vacancies before the append. Checking the individual starts separately gives the same exclusions. Exactly **c=40,42,48** produce a wheel-admissible mismatch on these carriers, at physical spans 266,270,282 respectively. The one-bit collision holds for all three. A comparison of the eighth and ninth gaps does separate these particular words; it has not been proved to work across the full collection of records.

## Replay

```js
const A=[1,2,4,8,6,12,12,6,12,12,12,6],B=[1,2,4,8,6,12,12,12,6,12,12,6];
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
const tail=w=>{let t=[];while(w.length){t.push(w.at(-1));w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}return t;};
function inv(w){
 let S=new Set([1]);
 for(const y of tail(w).reverse())S=new Set([...S].flatMap(x=>y>=x?[y+x,y-x]:[y+x]));
 return [...S].filter(x=>x).sort((a,b)=>a-b);
}
function offsets(w,p){let a=0;return new Set([0,...w.map(x=>a=(a+x)%p)]);}
const k=w=>[w.slice(0,4),w.slice(-4),w.slice(3).map((_,i)=>w.slice(i,i+4).join(",")).sort()];
const a=inv(A),b=inv(B),ps=[3,5,7,11,13];
eq(a,Array.from({length:18},(_,i)=>2*i+2));eq(b,Array.from({length:24},(_,i)=>2*i+2));
for(const common of [false,true]){
 const c=b.filter(x=>!a.includes(x)).filter(x=>ps.every(p=>{
  const u=offsets([...A,x],p),v=offsets([...B,x],p);return common?new Set([...u,...v]).size<p:u.size<p&&v.size<p;
 }));
 eq(c,[40,42,48]);
 for(const x of c){
  const u=[...A,x],v=[...B,x];eq(k(u),k(v));
  const bit=y=>+(y%5===1||y%5===2);eq(u.map(bit),v.map(bit));eq(u.map(y=>y%6),v.map(y=>y%6));
 }
}
```
