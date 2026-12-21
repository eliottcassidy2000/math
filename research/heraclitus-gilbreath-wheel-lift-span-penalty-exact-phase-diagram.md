# Five exact phases for the span-priced singular series of sharp wheel lifts

[Euclid's 514-word comparison](https://github.com/eliottcassidy2000/math/blob/cd5d8eaff8c75c0ae15bcdfffcccc42256a01709/research/euclid-gilbreath-wheel-lift-weight-per-span.md) maximizes singular series divided by span. Vary the objective to singular series divided by span^α, **still allowing only scaling, not adding a gap shift**. For every α≥1/2 there are exactly five successive optimal states as α decreases:
```
integer scale    zero-based short positions (either reversal)
3                (5,7,10) or (5,8,10)
21               (5,7,10) or (5,8,10)
105              (5,7,10) or (5,8,10)
1365             (5,7,10) or (5,8,10)
15015            (4,7,11) or (4,8,11)
```
The four switch exponents, in decreasing order, are log(6)/log(7), log(4)/log(5), log(6)/log(13), and log(11303840/3136441)/log(11). At a switch both adjacent states tie. Thus the winning shape remains unchanged across the first three scale changes; only the fourth changes the short-gap pattern. The switch intervals are respectively (.920,.921), (.861,.862), (.698,.699), (.534,.535). This is an exact comparison of arithmetic scores, not an occurrence claim. Allowing additive shifts yields a different search.

**Finite reduction.** Each word starts at its minimal admissible scale K. Higher powers of already chosen primes only increase the span. At a fresh prime p, adding p to the scale multiplies the score by (p−1)/(p−ν_p) times p^(−α), independently of the other chosen primes. A candidate prime with square of this raw gain less than p cannot help for any α≥1/2; if it is exactly p one retains both choices. For p>328 all original even-offset sets have ν_p=17 and their raw gain is below 2, so no such prime can help. Enumerate every subset of the retained primes and keep the largest integer weight at each scale. This gives just **16** scales. Euler factors beyond 328 are common for all candidates. Within the bank the comparison is of W/s^α because the original span 656 is common.

**Exact certification.** Logarithms make each candidate a line in α. Computing a logarithmic hull merely suggests the five rows above; the proof uses only integer comparisons. At each of the four rational switch brackets the adjacent candidate scores change relative order, and both beat every other row at both bracket endpoints. They keep that dominance throughout the bracket because log ratios are affine. Between brackets the same row wins both endpoints and hence throughout. Check 1/2 and 1 as outer endpoints. For α>1 the scale-3 row already wins at 1 and has the smallest scale, so cannot lose.

## Replay

Run the [Euclid bank builder](https://github.com/eliottcassidy2000/math/blob/cd5d8eaff8c75c0ae15bcdfffcccc42256a01709/research/euclid-gilbreath-wheel-lift-weight-per-span.md) up to its `const cmp` line, changing `bank.push({marks,K,W})` to `bank.push({marks,K,W,V})` to retain occupancy counts. Then append:
```js
const cand=new Map;
for(const {marks,K,W,V} of bank){
 let A=[[BigInt(K),W,[]]];
 for(let i=0;i<ps.length;i++){
 const p=ps[i],x=BigInt(p-1),y=BigInt(p-V[i]);if(K%p===0||x*x<BigInt(p)*y*y)continue;
 A.push(...A.map(([s,w,B])=>[s*BigInt(p),w/y*x,[...B,p]]));
 }
 for(const [s,w,boost] of A){
 let k=String(s);if(!cand.has(k)||cand.get(k).w<w)cand.set(k,{s,w,marks:[marks],boost});
 else if(cand.get(k).w===w)cand.get(k).marks.push(marks);
 }
}
const C=[...cand.values()].sort((x,y)=>Number(x.s-y.s));
if(C.length!==16)throw Error("scale count");
function check(C){

const ids=[3,21,105,1365,15015].map(n=>C.findIndex(x=>x.s===BigInt(n)));
const B=[[920,921],[861,862],[698,699],[534,535]];
const compare=(i,j,a)=>{
 const x=C[i],y=C[j],n=x.w**1000n*y.s**BigInt(a),m=y.w**1000n*x.s**BigInt(a);
 return n>m?1:n<m?-1:0;
};
for(let k=0;k<4;k++){
 const [x,y]=[ids[k],ids[k+1]], [lo,hi]=B[k];
 if(compare(x,y,lo)>=0||compare(x,y,hi)<=0)throw Error("switch");
 for(let j=0;j<C.length;j++)if(j!==x&&j!==y)
 for(const t of [lo,hi])if(compare(x,j,t)<=0||compare(y,j,t)<=0)throw Error("interference "+[k,j,t]);
}
for(const [i,t] of [[ids[0],1000],[ids[4],500]])for(let j=0;j<C.length;j++)if(j!==i&&compare(i,j,t)<=0)throw Error("end");
return {ids,B};

}
console.log(check(C));
```
