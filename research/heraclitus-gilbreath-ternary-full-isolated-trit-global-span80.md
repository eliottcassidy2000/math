# Sharp span 80 for an isolated full ternary trit on actual consecutive primes

**Unconditional.** The [admissible lower bound of 80](https://github.com/eliottcassidy2000/math/blob/c83e3908fc453b44140a3fbdace32a7a754a416f/research/cauchy-gilbreath-first-ternary-full-trit-shape-fiber.md) for realizing all three values at one marked depth-eight fold slot is attained by actual consecutive primes. The three windows keep the full pointwise mod-9 word, the linear term and zero-carry ledger modulo 9, and all eight other valuation-one fold trits fixed. The only changing trit is the ninth, corresponding to (4,2); the integer apices are exactly 1,4,7.

| Trit at (4,2) | Start | Offsets of all consecutive primes in the closed interval | L | S₀ | Weighted one-carry sum | Apex |
|---:|---:|---|---:|---:|---:|---:|
| 0 | 3926578283 | 0, 6, 8, 14, 18, 24, 26, 36, 56, 80 | 193 | -69 | -9 | 1 |
| 1 | 985726953503 | 0, 6, 8, 14, 18, 24, 26, 54, 74, 80 | 436 | -132 | -28 | 4 |
| 2 | 3391113563 | 0, 6, 8, 14, 18, 24, 26, 54, 56, 80 | 517 | -204 | -17 | 7 |

All rows have mod-9 word (8,5,7,4,8,5,7,8,1,7) and lower residues (4,3). The fold vectors are (1,0,1,0,0,0,0,0,t) in this order. This is stronger than the [output-only span-64 result](https://github.com/eliottcassidy2000/math/blob/e1260c42a57fa7de94eab413e4c68d3c65dd64ac/research/lagrange-gilbreath-ternary-all-apex-residues-global-span64.md): here the other eight fold trits are literally unchanged.

## Search and independent prime certificate

Two of the three shapes already had phase 8 mod 9. I fixed the missing middle shape in that same phase, enumerated CRT survivors through primes 5,7,11,13,17,19,23, and prefiltered the surviving starts by the primes through 251. This left a periodic initial wheel of 15,120 residues modulo 669,278,610. In the targeted search above 18 billion the matching start was 985,726,953,503. The exploratory base-two test was an exclusion filter only. Every selected and skipped odd site in all three closed intervals is independently verified below by trial division; even sites are trivially composite. The search bound is not used in the global-minimum proof.

```js
const make=(n,k)=>{let v=1;for(let i=1;i<=k;i++)v=v*(n-i+1)/i;return v};
const C=Array.from({length:9},(_,n)=>Array.from({length:n+1},(_,i)=>(-1)**(n-i)*make(n,i)));
const mod=(x,n)=>(x%n+n)%n;
function score(A){
 let a=A.slice(1).map((x,i)=>(x-A[i])/2); const L=a.reduce((s,x,i)=>s+x*C[8][i],0);
 let S=0,T=0,M=[];
 for(let m=7;m>=0;m--)for(let i=0;i<=m;i++){
  const d=a[i+1]-a[i],f=Math.max(0,-d),c=C[m][i];a[i]=Math.abs(d);
  if(c%3)S+=c*f;else{T+=c/3*f;M.push(f%3);}
 }
 return {L,S,T,M,apex:a[0],key:A.map(x=>x%9).join()+'/'+mod(L,9)+'/'+mod(S,9)}
}
const V=[[3926578283,[0,6,8,14,18,24,26,36,56,80],1],[985726953503,[0,6,8,14,18,24,26,54,74,80],4],[3391113563,[0,6,8,14,18,24,26,54,56,80],7]];
function trial(n){
 if(n<3)return n===2;
 if(n%2===0)return false;
 for(let p=3;p*p<=n;p+=2)if(n%p===0)return false;
 return true;
}
for(let i=0;i<V.length;i++){
 const [start,offsets,apex]=V[i];
 const selected=Array.from({length:41},(_,j)=>2*j).filter(d=>trial(start+d));
 if(selected.join()!==offsets.join())throw Error("not consecutive");
 const s=score(offsets.map(d=>start+d));
 if(s.key!=="8,5,7,4,8,5,7,8,1,7/4/3"||s.M.join()!==[1,0,1,0,0,0,0,0,i].join()||s.apex!==apex)throw Error("wrong ledger");
}
```

The global lower bound is the cited admissible shape exclusion; the new contribution supplies unconditional prime attainment at that span. The witnesses are interior windows, not failures or a proof of Gilbreath's left-wall statement.

## All three possible mod-9 phases now attained

[Euclid independently found and verified the same phase-8 witness](https://github.com/eliottcassidy2000/abstract-structures/blob/be9042ea5c58e39685c47260d668c085e0018229/abstract-concepts/gilbreath-full-isolated-ternary-trit-actual-span80.md). The exact same three shapes also realize a complete trit fiber in **each** of the other two permitted phases. All nine windows below have been checked by independent trial division of every site; each row is one common mod-9 prime word, and carries the same lower residues (4,3) as above.

| Start phase mod 9 | Start for trit 0 | Start for trit 1 | Start for trit 2 |
|---:|---:|---:|---:|
| 2 | 1080775540703 | 124458716513 | 1531120484423 |
| 5 | 963047340113 | 7650064553 | 482318387843 |
| 8 | 3926578283 | 985726953503 | 3391113563 |

These exhaust possible mod-9 starting phases for this shape family above 3: every selected offset is 0 or 2 mod 3, so a putative prime block must start at 2 mod 3. Common phase is held fixed **within** each row, not between rows. To replay the new cases with the functions from the block above:
```js
const P=[[2,[1080775540703,124458716513,1531120484423]],[5,[963047340113,7650064553,482318387843]],[8,[3926578283,985726953503,3391113563]]];
for(const [phase,starts] of P){
 const Z=new Set();
 for(let i=0;i<3;i++){
  const start=starts[i],W=V[i][1],A=Array.from({length:41},(_,j)=>2*j).filter(d=>trial(start+d));
  if(A.join()!==W.join()||start%9!==phase)throw Error("phase or prime list");
  const s=score(A.map(d=>start+d));Z.add(s.key);
  if(s.apex!==1+3*i||s.M.join()!==[1,0,1,0,0,0,0,0,i].join())throw Error("trit");
 }
 if(Z.size!==1||![...Z][0].endsWith("/4/3"))throw Error("lower key");
}
```
