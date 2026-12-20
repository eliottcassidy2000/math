# Cap-nine depth-three positive run ceiling is 23 through 10^15

No run of **24** strictly positive multiples of three in the third half-gap difference row, with half-gaps at most nine, starts at a prime in (41,10^15]. This lowers the finite ceiling to **23**. It does not assert that 23 occurs. It advances [Gauss's length-26 exclusion](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-gilbreath-cap-nine-no-length26-through-quadrillion.md) and independently matches [Cauchy's length-25 exclusion](https://github.com/eliottcassidy2000/math/blob/95311a048ff5aabadb0cef5f5635eb9554c54254/research/cauchy-gilbreath-cap-nine-no-length25-through-quadrillion.md).

| Appended cells | Marked 1155-wheel words | Excluded at 13 | Marked start candidates after 41 | Largest least selected-site blocker |
|---:|---:|---:|---:|---:|
| 26 (control) | 20 | 12 | 9,992,393 | 463 |
| 25 | 64 | 44 | 24,485,839 | 883 |
| 24 | 132 | 92 | 49,339,606 | 883 |

The two other residue lanes stop at 9 and 6 cells by the [width-nine positive wheel result](https://github.com/eliottcassidy2000/abstract-structures/blob/c7498d876d22b8edb768f9b46cc3ed1e6b052e29/abstract-concepts/gilbreath-depth-three-positive-cap-nine-wheel-cutoff.md). For lane zero, record each terminal residue mod 1155 and the last three half-gaps. With D(a,b,c)=||a−b|−|b−c||, an append is legal exactly when the next site is a wheel unit and the new D value has the same residue mod 3 but is a different integer. Retain the forward reachable sets; backtrack only from layer 24 to give all marked words. A 24-cell word has 27 gaps and 28 selected sites.

At starting half-coordinate phase s, the ordinary prime start is 2s mod 1155. The 92 rejected words already cover all residues mod 13. For each remaining word, expand that forced residue by CRT through primes 13,17,19,23,29,31,37,41, dropping any residue with a selected site divisible by the new prime; then enforce an odd start. The table counts **marked** candidates, not a union of distinct starts across words. Each one has a selected site with least further blocker at most 883. No skipped site was tested. All integers in this replay (including iterated CRT modulus and positions) are below 2^53; division is only used for small integer operations, divisibility, and safe remainder arithmetic.

The largest blocker is necessary for this selected-site sieve: start 228290959468961 and word `373218487848762678151815123` at phase 1003 have no smaller selected-site divisor, and offset 6 gives
```
228290959468961 + 6 = 883 × 258540157949.
```
An independent BigInt residue check found no smaller selected divisor for the containing length-25 word, which suffices for this prefix. As a control the recurrence exactly reproduces both the length-26 total and its maximum blocker.

## Complete replay

```js
const catalog=function(L){
const W=1155,D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c)),valid=Array.from({length:2*W},(_,i)=>[3,5,7,11].every(p=>i%p)),U=x=>valid[(x+W)%W],G=new Map(),R=new Map();
for(let u=0;u<W;u++)if(U(u))for(let a=1;a<=9;a++)for(let b=1;b<=9;b++)for(let c=1;c<=9;c++){let d0=D(a,b,c);if(d0%3||!U(u-c)||!U(u-c-b)||!U(u-c-b-a))continue;
let s=1000*u+100*a+10*b+c;let out=[];for(let d=1;d<=9;d++)if(U(u+d)&&D(b,c,d)%3===0&&D(b,c,d)!==d0){let q=(u+d)%W*1000+100*b+10*c+d;out.push(q);if(!R.has(q))R.set(q,[]);R.get(q).push(s);}G.set(s,out);}
let A=[new Set(G.keys())];for(let i=0;i<L;i++){let B=new Set();for(let u of A[i])for(let v of G.get(u))B.add(v);A.push(B);}
let T=[];function back(k,v,w){if(k){for(let p of R.get(v)??[])if(A[k-1].has(p))back(k-1,p,(v%10)+w);}else{w=String(v%1000)+w;let d=[...w].reduce((s,x)=>s+Number(x),0),total=(Math.floor(v/1000)-Number(w[0])-Number(w[1])-Number(w[2])+W)%W;T.push([w,total,d]);}}
for(let v of A[L])back(L,v,"");return T.sort((a,b)=>a[1]-b[1]||a[0].localeCompare(b[0]));
};
const scan=function(rows,X,top){
const ps=[];for(let p=13;p<=top;p+=2){let yes=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){yes=false;break;}if(yes)ps.push(p);}
let out=[];
for(const [w,phase,d] of rows){
let O=[0];for(let a of w)O.push(O.at(-1)+2*Number(a));
let tab=ps.map(p=>[p,Uint8Array.from({length:p},(_,r)=>+O.some(o=>(r+o)%p===0))]);
let wheel=tab.filter(([p])=>p<=41),block=tab.filter(([p])=>p>41),resCount=0,size=0,max=0,maxAt=0,surv=[],Z=1155;
function expand(k,a,W){if(k===wheel.length){resCount++;for(let n=(a%2?a:a+W);n<=X;n+=2*W){if(n<=41)continue;size++;let p=0;for(let [q,s] of block)if(q<n&&s[n%q]){p=q;break;}if(!p){if(surv.length<50)surv.push(n);}else if(p>max){max=p;maxAt=n;}}return;}
let [p,S]=wheel[k];for(let j=0;j<p;j++){let y=a+j*W;if(!S[y%p])expand(k+1,y,W*p);}}
expand(0,2*phase%Z,Z);
out.push({w,phase,span:2*d,resCount,size,max,maxAt,surv});}
return out;
};
for(const [L,want,drop,size,high] of [
 [26,20,12,9992393,463],[25,64,44,24485839,883],[24,132,92,49339606,883]
]){
 const C=catalog(L);
 const A=C.filter(([w])=>{let O=[0];for(let a of w)O.push(O.at(-1)+2*Number(a));return new Set(O.map(o=>o%13)).size!==13;});
 const R=scan(A,10**15,883);
 if(C.length!==want||C.length-A.length!==drop||R.some(x=>x.surv.length)
       ||R.reduce((s,x)=>s+x.size,0)!==size||Math.max(...R.map(x=>x.max))!==high) throw Error("replay");
}
```

The [sharp recurrent transients](https://github.com/eliottcassidy2000/math/blob/d0f614e0a20ed45ad488b25de9ca5d76b80/research/weil-gilbreath-cap-nine-sharp-affine-transfer-thresholds.md) price confined wheel segments, not realizability. The [minimum blocker modulus for the rigid 28-cell word](https://github.com/eliottcassidy2000/math/blob/94e94f4db26c8491587b907dc410f2a941192c26/research/gilbreath-cap-nine-span330-minimum-blocker-modulus.md) forces unselected sites to be composite as a separate problem, whereas the present exclusion needs just one *selected* composite per word and start. The [marked-precision atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) motivates keeping the start phase paired with the exact word before adding primes. No uncapped run or prime-2 wall estimate follows.
