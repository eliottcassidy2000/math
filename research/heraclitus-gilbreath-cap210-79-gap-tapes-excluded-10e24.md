# The eight 79-gap cap-210 Gilbreath tapes cannot start by 10^24

The [cap-210 wheel at depth six](https://github.com/eliottcassidy2000/math/blob/ef7fd9240c8e12ca4815ad9727b0a9db539265bb/research/gilbreath-depth-six-first-reset-cap210-exact-wheel.md) has two 80-gap extremal tapes. They have already been excluded up to [10^24](https://github.com/eliottcassidy2000/math/blob/e43c370c9de79c84243b0ec2c33d9c5a55944c86/research/heraclitus-gilbreath-cap210-extremal-starts-excluded-10e24.md) and, subsequently, [10^29](https://github.com/eliottcassidy2000/math/blob/91820fc941ff9e7b622674506820489ebd83bb61/research/gilbreath-cap210-extremal-starts-excluded-10e29.md). This pass goes down one **length** rather than raising the height for the same two words.

**Result.** At cap 210 and depth six, an 80-endpoint candidate at 79 gaps has exactly eight possible wheel-admissible tapes for starts above 97. Four are trims of the extremal pair and four are not. None can start at a prime ≤10^24. Including the 80-gap exclusion, this gives at most **78 gaps, or 72 consecutive positive-range saturated windows**, for actual consecutive primes with starting prime at most 10^24. There is no claim that 78 gaps occur.

## The four reversal pairs

Let F=(60,162,150,174,150,36,174,96,84,126). Double each displayed pulse and put six 210s between adjacent pulses. Add the numbers of initial/final 210s shown. Each row and its reversal give distinct tapes.

| Tape | Initial/final 210 counts | Pulse list | Span | Forward/reverse CRT base counts | Forward/reverse last primes needed |
|---|---|---|---:|---:|---:|
| 1 | 2,3 | F | 14814 | 1129874 / 1129647 | 179 / 157 |
| 2 | 3,2 | F | 14814 | 695191 / 695237 | 151 / 157 |
| 3 | 3,2 | F with final 126 replaced by 198 | 14958 | 564425 / 564044 | 191 / 157 |
| 4 | 3,2 | reversed F with final 60 replaced by 198 | 15090 | 661420 / 661350 | 157 / 157 |

**Enumeration.** Rerun the linked depth-six reset DFS unchanged except that record stores a set of normalized words at each length 76,…,80, rather than only the longest. This enumerates partial boundary pulses too. The reproducibility counters are the same 274 surviving starts and 68,722 visited reset nodes; the five distinct-word counts are 436,80,30,8,2. The no-reset case still has at most 27 gaps by the original certificate. Directly folding the eight 79-gap words checks all 584 windows. Since each word has 80 endpoints, wheels beyond 97 cannot invalidate any one word's abstract admissibility; they still refine the possible starts.

**Height-bounded CRT.** Here are the four exact base-prime lists in order, applied also to the reversals:
```
1 [2,5,7,11,13,17,19,23,37,31,29,53,43,47,41,61,3,71,79]
2 [2,5,7,11,13,17,19,23,31,37,29,53,43,47,41,61,3,71,79]
3 [2,5,7,11,13,17,19,23,29,31,37,43,53,41,47,61,3,67,71]
4 [2,5,7,11,13,17,19,23,37,53,31,29,43,41,47,3,71,61,59]
```
Use the following replay on the offset list Z (including 0), and on each reversed offset list span−Z. This needs no primality heuristic.
```js
function bounded(Z,base){
 const X=10n**24n;
 const ps=[]; for(let p=2;p<=191;p++){
   if(!ps.some(q=>q*q<=p&&p%q===0))ps.push(p);
 }
 const allowed=new Map(ps.map(p=>[p,Array.from({length:p},(_,r)=>r)
    .filter(r=>Z.every(z=>(z+r)%p!==0))]));
 let S=[0n],M=1n;
 for(const p of base){
   const P=BigInt(p),m=Number(M%P);
   let inv=1; while(inv*m%p!==1)inv++;
   const next=[];
   for(const r of S){
     const z=Number(r%P);
     for(const a of allowed.get(p)){
       const j=((a-z)*inv%p+p)%p,x=r+BigInt(j)*M;
       if(x<=X)next.push(x);
     }
   }
   S=next; M*=P;
 }
 if(M<=X)throw Error("modulus not large enough");
 const initial=S.length;
 for(const p of ps){
   if(base.includes(p))continue;
   const keep=new Set(allowed.get(p)),P=BigInt(p);
   S=S.filter(r=>keep.has(Number(r%P)));
   if(!S.length)return [initial,p];
 }
 throw Error("surviving residue");
}
```
The base moduli for rows 1–4 are respectively 11150347983812096614324770, the same value again, 9456624239435575609617210, and 8327475076517894939812170. Each exceeds the cutoff. At every stage, adding a new congruence replaces the least representative r by r+jM with j≥0, so discarding r>X is exact. In particular this is not a scan of 10^24 starting positions.

The wheel excludes all proposed starts above 191; small starts could equal a wheel prime and require a separate check. Sieving through 20,000 and folding actual consecutive gaps at each of the 43 prime starts at most 191 gives maximum one saturated window, starting at 3. The theorem constrains a finite family of saturated tapes, not arbitrary leading-wall failure.