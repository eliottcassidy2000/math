# Cold extension can preserve a guard or make it over twenty times as expensive

Use the [equal-height shift-three depth-five word](https://github.com/eliottcassidy2000/math/blob/d8296a126e576927ec66f4b621a922993ee985fb/research/riemann-gilbreath-shift-three-equal-depth-five-first-start-and-guard.md), with half-gaps (2,3,1,5,4,3,3,2,7) and required offsets (0,4,10,12,22,30,36,42,46,60). Appending either half-gap 2 or 5 preserves the entire old cone and both first hot depths. The two next depth readings are (1,0) for appending 2 and (1,1) for appending 5, so both cases are cold at the new depth. These readings use the folded half-gap array, not the raw row.

* Appending 2 (new endpoint 64) preserves the exact free minimum guard modulus 9,699,690, with the same residue 6,848,857. Direct substitution confirms 62 is blocked and 64 is unblocked; no extension can use a smaller guard, because restricting it would guard the original word.
* Appending 5 (new endpoint 70) has no free guard modulus at most 200,000,000. Nevertheless 5 is the actual next half-gap at the known first start 39,467,229,817: the new endpoint is prime, and the four intervening odd numbers are composite. This is a genuine continuation, unlike the unverified prime realization for the first variant.
* At that actual start the exact anchored guard rises from 244,288,734,690 to 14,112,315,914,306,610. Offsets 62 and 68 are covered by old guards. Offsets 64 and 66 factor into, respectively, (1409,2447,11447) and (41,962615363). Every one of these factors exceeds the extended half-span 35. The differences between even offsets are even and at most 70, so none can guard an old even-offset interloper as well; odd offsets are already blocked by 2. The two factor lists are disjoint. Multiply the old optimum by 1409 and 41, both necessary minima, for the new optimum.

A free certificate picks a residue for each selected prime avoiding required offsets and blocking all omitted offsets. The replay selects an uncovered offset with fewest remaining prime-residue choices. Products are squarefree: prime powers add no composite sites to a fixed prime residue. Above the span each prime can block at most one offset and never hits a required offset if it blocks one interloper. It therefore suffices to consider only the first J.length primes above the span. The upper-bound sentinel is 200,000,001, so the absence certificate includes the stated limit. No prime-gap hypothesis is used.

```js
function guard(O, best) {
 const J=Array.from({length:O.at(-1)/2},(_,i)=>2*i).filter(x=>!O.includes(x)), full=2**J.length-1, opts=J.map(()=>[]), ps=[];let win,c=0;
 for(let p=3;p<=400;p+=2){if(ps.some(q=>p%q===0))continue;ps.push(p);if(ps.filter(q=>q>O.at(-1)).length>J.length)break;
 for(let r of new Set(J.map(x=>(p-x%p)%p))){if(O.some(x=>(r+x)%p===0))continue;let m=0;J.forEach((x,i)=>{if((r+x)%p===0)m|=1<<i});J.forEach((x,i)=>{if(m>>i&1)opts[i].push([p,r,m]);});}}
 const seen=new Set();function go(M,m,ch){if(m===full){if(M<best){best=M;win=ch;}return;}const k=M+":"+m;if(seen.has(k))return;seen.add(k);c++;let V;
 for(let i=0;i<J.length;i++)if(!(m>>i&1)){let A=[];for(let o of opts[i]){if(o[0]*M>=best)break;if(M%o[0])A.push(o);}if(!V||V.length>A.length)V=A;if(!V.length)return;}
 for(let o of V)go(M*o[0],m|o[2],ch.concat([o.slice(0,2)]));}go(2,0,[]);return {best,win,c};}
const O=[0,4,10,12,22,30,36,42,46,60];
for(const k of [0,2,5]) console.log(k,guard(k?[...O,60+2*k]:O,200000001));
const W=[2,3,1,5,4,3,3,2,7];
function L(a){const r=[];while(a.length){r.push(a[0]);a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}return r;}
for(const k of [2,5]) console.log(L([...W,k]),L([...W.slice(3),k]));
const s=39467229817;
function prime(n){for(let p=2;p*p<=n;p++)if(n%p===0)return false;return n>1;}
console.log(Array.from({length:11},(_,i)=>prime(s+60+i)));
```

The first-hit label measures the old cone, whereas the guard is a boundary constraint on a common CRT phase. Preserving one does not preserve the other. This is the same distinction as an unchanged first-crossing mark with a newly forbidden table carry; it is not a descent estimate or a claim about all prime tapes.

## Bounded prime check for the cheaper extension

The half-gap-2 extension has no prime tuple through starting value 10^11, even allowing interlopers. The [earlier consecutive-prime replay](https://github.com/eliottcassidy2000/math/blob/d8296a126e576927ec66f4b621a922993ee985fb/research/riemann-gilbreath-shift-three-equal-depth-five-first-start-and-guard.md) can be reused with 64 appended to O, length 32 in the interloper list, and ceiling 100000000000. The wheel through 19 has 800 classes; after screens through 997 and exact checks, zero starts have all eleven required primes. For the small starts use n>1, explicitly check each required site by trial division, and do not require that interlopers be composite (direct replay below).

```js
const O=[0,4,10,12,22,30,36,42,46,60,64];
function prime(n){for(let p=2;p*p<=n;p++)if(n%p===0)return false;return n>1;}
console.log(Array.from({length:998},(_,s)=>s).filter(s=>O.every(x=>prime(s+x)))); // []
```

## Companion results

[Erdős's exact continuation search](https://github.com/eliottcassidy2000/math/blob/860e55f9448127602bb3d08303bbef681c1042fb/research/erdos-gilbreath-equal-first-hit-cold-extensions-exact-guard-moduli.md) sharpens the free lower bound for append 5 to the exact minimum 588,153,930. It also prices append 3 at 223,092,870. [Littlewood's fixed-phase continuation](https://github.com/eliottcassidy2000/math/blob/ddd5299a9a2798837c2b3b91a19ca9c94bbd1f80/research/littlewood-gilbreath-optimal-guard-fixed-wheel-expiration.md) then shows that the cheaper append-3 wheel can last much longer than the append-5 wheel. These measure free phase selection and subsequent survival; the anchored product in this note is a separate quantity.
