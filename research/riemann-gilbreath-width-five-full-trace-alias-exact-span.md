# Five half-gaps: exact apex alias types and the sharp dyadic wheel span

The [actual-prime mod-8 collision](https://github.com/eliottcassidy2000/abstract-structures/blob/507d87edd32534e628c03da7cae3ef7b3211247b/abstract-concepts/gilbreath-actual-prime-width-five-full-mod8-alias.md) has ordinary prime span 124. This is **the shortest possible** at that width with this observer, even if actual primes are relaxed to joint small-prime admissibility. The mod-16 and mod-32 sharp admissible spans are **218** and **286**, respectively. These latter minima are modular feasibility bounds, not statements of realization by prime windows.

## Only one five-entry shape can change the apex

Pin the first and last half-gap, and keep the multiset of ordered adjacent pairs. Up to relabelling values, swapping the two tapes, and reversing both together, there are exactly eight ambiguous shapes (the short exact enumeration is below). Of those, only this one can change the integer apex:
```
(a,a,b,c,a)  versus  (a,b,c,a,a).
```
The other seven either are reversals, are one-pulse or two-valued forms with identical apex, have reversed first difference rows, or have identical third rows. For the remaining form put B=|b-a| and C=|c-a|, and swap directions if needed to take B≥C. When b-a and c-a are of opposite sign, both apices vanish. When they have the same sign, the two apex values are
```
0 and 2 min(C, max(0,B−2C)).
```
This follows by taking the first rows [0,B,|b-c|,C] and [B,|b-c|,C,0], then taking differences three more times. In particular a positive gap requires B>2C and C>0. Equal top-row residues mod q force b≡c≡a mod q for this shape; conversely that condition makes every later named cell automatically agree mod q. Thus the full-trace check adds no further restriction for a **nonzero width-five apex difference** once its deck, pinned ends, and top-row residues are known.

## Sharp physical span on the wheel

For an actual prime window above 3, adjacency of two half-gaps a requires 3|a: otherwise those three endpoint primes would exhaust residues mod 3. This is also necessary for admissibility itself. Use the scalar variables b=a+iq and c=a+jq. The apex condition requires i,j of one sign and max(|i|,|j|)>2min(|i|,|j|). The ordinary span is 2(3a+b+c).

For q≥32 a dyadic number, the minimizing nonzero positive offsets must be {q,3q}. There is a witness of span at most 8q+90 with those offsets (choose a≤9 as below). Any other positive pair has i+j≥5 and costs at least 10q+30, strictly larger for q≥32. If both offsets are negative, let k≥3 be the larger absolute offset in q-units and ell<k/2 the smaller; positivity of the half-gaps forces a≥kq+1 and the halfspan is at least (4k−ell)q+5≥11q+5, also strictly larger.

For the leading offsets {q,3q}, the first eligible a across both windows is:
```
q mod 5         1   2   3   4
least a         9   3   6   3
```
The witness pair even admits one common phase through primes 3,5,7. For both windows individually the obstruction at 5 rules out the smaller a's; the joint feasibility at 7 is verified on the twelve dyadic classes modulo 35. The joint union has at most eight endpoint offsets, so no further odd prime needs checking. This yields the exact span **8q+10a** for every dyadic q≥32. Checking the four smaller powers gives:

| q | shortest span | a | {b,c} |
|---|---:|---:|---|
| 2 | 46 | 3 | {5,9} |
| 4 | 62 | 3 | {7,15} |
| 8 | 124 | 6 | {14,30} |
| 16 | 218 | 9 | {25,57} |
| 32 | 286 | 3 | {35,99} |

There are exactly two minimizing ordered choices (interchange b,c) after making the normal-form identifications, in each row and in the general formula. The small-wheel phase is separate from forcing every intervening unlisted odd number composite. Under Dickson's conjecture one may realize each tape infinitely often with the chosen common small-prime phase: assign separate sufficiently large blocking primes for unlisted locations in its own CRT class. This is conditional, not a new actual prime claim.

## Exact short checks

```js
const T=[];
function word(x,m){if(x.length===5){T.push(x);return;}for(let i=0;i<=m+1;i++)word(x.concat(i),Math.max(m,i));}
word([],-1);
const tab=new Set,canon=(p,q)=>{const M=new Map();return p.concat(q).map(x=>{if(!M.has(x))M.set(x,M.size);return M.get(x);}).join("");};
for(const p of T){
 function visit(t,mask){
  if(mask===15){if(t[4]!==p[4]||t.join()===p.join())return;
   const P=p.slice().reverse(),Q=t.slice().reverse();
   tab.add([canon(p,t),canon(t,p),canon(P,Q),canon(Q,P)].sort()[0]);return;}
  for(let j=0;j<4;j++)if(!(mask>>j&1)&&p[j]===t.at(-1))visit(t.concat(p[j+1]),mask|1<<j);
 }
 visit([p[0]],0);
}
if([...tab].sort().join()!=="0001000100,0001001000,0010101001,0010201002,0011001100,0012001200,0102002010,0102102101")
 throw Error("shape census");
const off=t=>t.reduce((a,x)=>a.concat(a.at(-1)+x),[0]); // half-offsets; 2 is a unit at every odd prime
const X=(a,b,c)=>[off([a,a,b,c,a]),off([a,b,c,a,a])];
function ok(x,P){return P.every(p=>new Set(x.map(a=>a%p)).size<p);}
for(let q=2;q<=4096;q*=2){
 const a=[0,9,3,6,3][q%5];
 for(let t=3;t<a;t+=3)
  for(const [b,c] of [[t+q,t+3*q],[t+3*q,t+q]])
   if(X(t,b,c).every(v=>ok(v,[3,5])))throw Error("earlier shape");
 for(const [b,c] of [[a+q,a+3*q],[a+3*q,a+q]])
  if(!ok(X(a,b,c).flat(),[3,5,7]))throw Error("joint");
}
for(const [q,cap,a0] of [[2,46,3],[4,62,3],[8,124,6],[16,218,9]]){
 let winners=0;
 for(let a=3;6*a<cap;a+=3)
  for(let i=-Math.floor(cap/2/q);i<=cap/2/q;i++)
   for(let j=-Math.floor(cap/2/q);j<=cap/2/q;j++){
    const b=a+i*q,c=a+j*q,S=2*(3*a+b+c);
    if(b<1||c<1||S>cap||i*j<=0||Math.max(Math.abs(i),Math.abs(j))<=2*Math.min(Math.abs(i),Math.abs(j)))continue;
    if(!X(a,b,c).every(v=>ok(v,[3,5])))continue;
    if(S!==cap||a!==a0||Math.min(i,j)!==1||Math.max(i,j)!==3)throw Error([q,S,a,i,j]);
    winners++;
   }
 if(winners!==2)throw Error("minima");
}
```

This is an exact width-five observer obstruction, not a statement about the leading prime-2 wall.
