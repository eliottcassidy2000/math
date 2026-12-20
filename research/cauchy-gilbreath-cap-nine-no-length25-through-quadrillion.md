# No cap-nine length-25 depth-three prime run through 10^15

This sharpens [Gauss's length-26 exclusion](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-gilbreath-cap-nine-no-length26-through-quadrillion.md). For starting primes in (41,10^15], with all input half-gaps at most nine, there is no run of 25 strictly positive multiples of three in the third iterated absolute-difference row. Therefore **the finite ceiling is 24**. Attainment is not asserted.

The [three-lane wheel cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-depth-three-positive-cap-nine-wheel-cutoff.md) bounds the other two lanes by 9 and 6, so only lane zero can qualify. The 1155 wheel leaves 64 marked words (38 unmarked), each with 28 half-gaps and 29 prime sites. Exactly 44 marked words cover every residue at 13; the 20 remaining rows give **24,485,839** candidates after sieving selected sites through 41. Every candidate is eliminated by a divisor at a selected site, at most **883**. The cutoff is sharp for this selected-site test: start 228290959468961 in the indicated row has no smaller blocker and its site at offset 6 equals 883 × 258540157949. This does not use any of the skipped sites.

```
word                         phase  span  41-wheel count   maximum least blocker
9848781518151876267848784812    1142   304         1691982    491
8487815181518762678487848123    1151   292         1961184    349
3732151815187626784878481237      16   266          639209    337
4878151815187626784878481237       4   290         1999714    337
7321518151876267848784812373      19   266          596510    239
3781518151876267848784812373      13   278         1594734    853
8781518151876267848784812373       8   288         1666735    853
3732184878487626781518151873     178   278         1591557    389
9693969993999399699399633933     212   384          252423    229
3393369939969939993999693969     751   384          252405    277
3781518151876267848784812373     838   278         1592775    431
9693969993999399699399633933     982   384          252435    443
3732184878487626781518151237    1003   266          596187    439
3732184878487626781518151873    1003   278         1591297    353
3732184878487626781518151878    1003   288         1664224    883
7321848784876267815181512373    1006   266          638832    281
7321848784876267815181518784    1006   290         1998327    463
3218487848762678151815187848    1013   292         1960887    463
2184878487626781518151878489    1016   304         1691998    547
3393369939969939993999693969    1136   384          252424    311
```

## Replay

The graph stores the last three gaps and terminal phase p/2 mod 1155. A new gap is legal when the preceding difference value retains its class mod 3 but differs as an integer. Retain the reachable state sets through layer 25, then backtrack predecessor arcs to enumerate only words that actually hit layer 25. To sieve a row, lift the starting residue iteratively modulo 13,…,41. The tail mask for a prime p contains exactly the residues of starts with a selected site divisible by p. Scan tail primes in order, recording the first valid blocker. All integer calculations below are under 2^53, including the CRT modulus 304250263527210 and the checked start-plus-offset values.

```js
function cat(L){const W=1155,B=1000,D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c)),mod=x=>(x%W+W)%W,U=x=>![3,5,7,11].some(p=>x%p===0),G=new Map,R=new Map;
for(let r=0;r<W;r++)if(U(r))for(let a=1;a<=9;a++)for(let b=1;b<=9;b++)for(let c=1;c<=9;c++){const k=D(a,b,c);if(k%3||![r-c,r-c-b,r-c-b-a].every(U))continue;const v=r*B+100*a+10*b+c, E=[];for(let d=1;d<=9;d++){const h=D(b,c,d);if(h%3||h===k||!U(r+d))continue;const w=mod(r+d)*B+100*b+10*c+d;E.push(w);if(!R.has(w))R.set(w,[]);R.get(w).push(v)}G.set(v,E)}
let F=[new Set(G.keys())];for(let l=1;l<=L;l++){const next=new Set;for(const u of F.at(-1))for(const v of G.get(u))next.add(v);F.push(next)}
const out=[];for(const t of F[L]){function f(v,l,A){if(l===0){const word=String(v%B)+A.slice().reverse().join("");out.push({word,phase:mod(Math.floor(v/B)-String(v%B).split("").reduce((s,x)=>s+Number(x),0))});return}for(const u of R.get(v)??[])if(F[l-1].has(u)){A.push(v%10);f(u,l-1,A);A.pop()}}f(t,L,[]);}return out}
function sieveRows(rows,lim,cut){
const pp=[];for(let p=2;p<=cut;p++)if(!pp.some(q=>q*q<=p&&p%q===0))pp.push(p);
const W0=2310,lift=[13,17,19,23,29,31,37,41], U=[W0];for(const p of lift)U.push(U.at(-1)*p);
const out=[];
for(const {word,phase} of rows){
 const O=[0];for(const b of word)O.push(O.at(-1)+2*Number(b));const banned=p=>{const x=new Uint8Array(p);for(const o of O)x[(p-o%p)%p]=1;return x};
 const T=lift.map((p,i)=>{const B=banned(p);return Array.from({length:p},(_,r)=>Array.from({length:p},(_,j)=>j*U[i]).filter(v=>!B[(r+v)%p]))});
 const tail=pp.filter(x=>x>41).map(p=>[p,banned(p)]), hist=new Int32Array(cut+1);
 let count=0,top=0,ex=null,surv=[];
 function go(i,n){if(i===lift.length){for(let a=n;a<=lim;a+=U[i])if(a>41){count++; let killed=0;for(const [p,B]of tail)if(B[a%p]&&(a>cut||O.some(o=>a+o>p&&(a+o)%p===0))){killed=p;break}if(killed){hist[killed]++;if(killed>top){top=killed;ex=a}}else surv.push(a)}return}
 for(const v of T[i][n%lift[i]])if(n+v<=lim)go(i+1,n+v)}
 let n=2*phase%1155;if(n%2===0)n+=1155; go(0,n);const row={word,phase,span:O.at(-1),count,top,ex,surv};out.push(row);
}
return out}
const A=cat(25), kept=A.filter(({word})=>{
  let s=0;const seen=new Set([0]);
  for(const b of word){s+=2*Number(b);seen.add(s%13)}
  return seen.size<13;
});
if(A.length!==64||new Set(A.map(x=>x.word)).size!==38||kept.length!==20)throw Error("catalog");
const R=sieveRows(kept,10**15,883);
if(R.some(x=>x.surv.length)||R.reduce((s,x)=>s+x.count,0)!==24485839||
   Math.max(...R.map(x=>x.top))!==883)throw Error("sieve");
console.log(R);
```

This is a finite cutoff in the cap-nine model on interior prime runs, not a statement about uncapped gaps or the prime-2 wall.
