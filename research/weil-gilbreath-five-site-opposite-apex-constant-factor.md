# Opposite five-site apices: a uniform factor three above the forced primorial

Take the five-site tile 00?00 and the adaptive collar of length (0,2,1,0) indexed by r mod 4. Let n be the padded length. Write M_min for the least positive drift admitting both literal apices at one common prime-wheel phase. Let L be the least value of max(n-i,i+1) over selector addresses i=2,7,...,5r-3, and put

    B = product of odd primes p<=n with p=5 or p<L.

For every r>=2, **B <= M_min <= 3B**. The upper bound uses just two fixed raised selectors at the center and toggles the first selector. Compare [the polynomial-factor all-width bound](https://github.com/eliottcassidy2000/math/blob/2f2aacca87cab9f418364b5de179fcdfc2156f16/research/hadamard-gilbreath-five-site-opposite-apices-asymptotic-drift.md) and [Cauchy's exact B through 600 tiles](https://github.com/eliottcassidy2000/math/blob/99c78f2539d63f9f974e31b7ddfdf199568e7f33/research/cauchy-gilbreath-five-site-opposite-apex-half-primorial.md). This does not show that B always suffices.

## Lower bound and the two central raises

Work with half-offsets Mi+bit_i (the actual even offsets are twice these). At a common phase survivors form a subcube; opposite apices require a free Lucas-visible selector. At p=5 or 2p<=n an active prime gives no such pair, by the [singleton wheel argument](https://github.com/eliottcassidy2000/math/blob/4567dd82d5e9de39620bf0c0518c318f1c4a255b/research/nemenyi-gilbreath-five-site-collar-opposite-apex-minimum-drift.md). For larger active p<=n, only the baseline singleton interval [n-p,p-1] can open a hole: every repeated index class has a compulsory zero label. A free bit cannot open the hole in both tapes, so some other selector must be in that interval. No selector is in it if p<L. This proves B | M_min. For r=1 separately, the lone free selector forces every odd prime through n=7 to divide M, and 105 suffices.

For r>=5 fix the two raised addresses a<b=a+5 with a=(5r-1)/2 for odd r and a=5r/2-3 for even r. The first address j=2 is free: n-1 always has its binary 2-bit set, so Lucas gives that bit coefficient one. The [two-residue palette](https://github.com/eliottcassidy2000/abstract-structures/blob/HEAD/abstract-concepts/two-residue-palette-parity-to-literal-height.md) shows that after three folds the output is literally binary, not just binary modulo two. Directly, the second row is a sum of adjacent raw transition bits and the third row cancels their shared bit before applying the absolute value. Thus the apices differ by one in half-offset units. The small cases r=2,3,4 follow from Neményi's exact table linked above.

## Why only three multiples need testing

Write T(i)=max(n-i,i+1), so min(T(a),T(b))=L, and H=max(T(a),T(b)). Prime p dividing M is safe. At all other odd p<=n, p>n/2, divide the residue list by M mod p and let s=M^(-1) mod p. A candidate raised singleton a or b really opens a hole unless its predecessor i-s mod p lies in {a,b,j}, the union of raised bits of the two tapes.

* If p>=H both raised sites are baseline singletons. Both cannot be refilled: the two predecessor images are distinct, so blocking both requires a chain of length two or a two-cycle. A nonzero shift at an odd prime has no two-cycle. A chain must be j,a,b or j,b,a in forward order, with shift +5 or -5. The first would force a=7 because p>b; the second requires p=b+3, a multiple of 5 greater than 5. Neither can happen.
* For L<=p<H just one of a,b is a singleton. Checking the four collar residues shows that this interval contains at most two odd primes other than 5. For even r, H-L is zero or one; for r=1 mod 4 it is three with the first integer a multiple of 5. Only r=3 mod 4 can have two primes in the interval. Then a is the unique singleton, p=a+k for k in {1,2,4,5}, and one of two shift values can block it: -5 from b, or -(k+2) from j. If both values blocked two of the trial multipliers u,v in {1,2,3} for M=uB,vB, then 5u=(k+2)v mod p. For r>=11 those products are at most 21<p. Equality is impossible because k+2 is coprime to 5 and v<5. Thus each prime rules out at most one trial when two primes are present. The small r=7 case follows from the existing table. With only one prime, it can rule out at most two trials in any case.
* For p>n+1 the union has at most n+1 offsets; for p=n+1 the only three deleted baseline residues are a,b,n. If all three were refilled, summing the three inserted residues a+s,b+s,2+s forces 3s=n-2=-3 mod p. Then 2+s=1 is not a deleted residue. This is the same finite-hole logic as the [whole-family Q or 2Q criterion](https://github.com/eliottcassidy2000/math/blob/c3d9861463b6fb8eda0441300c39d06bfa6f9563/research/hadamard-gilbreath-five-site-apex-wheel-phase-and-forced-primes.md#exact-least-common-drift-for-the-entire-adaptive-family), but with simultaneous missing-residue constraints instead of a single hole.

CRT joins the safe phases at all relevant primes. The proof controls the drift cost of the local prime-wheel certificate, not prime occurrence or the leading Gilbreath wall. Among r=5,...,250 the fixed two-raise protocol requires B at 243 widths, 2B at two widths and 3B at one (r=11, where a different single raise already gives B). This distinction is why a restricted witness cost is not a global minimum.

```js
function verify(R){
const P=[];for(let p=3;p<=5*R+3;p+=2){let k=3;for(;k*k<=p&&p%k;k+=2){}if(k*k>p)P.push(p);}
let freq={},not1=[];
for(let r=5;r<=R;r++){
 const n=5*r+[0,2,1,0][r%4],j=2,a=r%2?(5*r-1)/2:5*r/2-3,b=a+5;
 const T=x=>Math.max(n-x,x+1),L=Math.min(T(a),T(b)),H=Math.max(T(a),T(b));
 const marked=Array.from({length:r},(_,i)=>5*i+2);
 if(!(n-1&2)||L!==Math.min(...marked.map(T)))throw Error("threshold");
 const P0=P.filter(p=>p<=n&&p!==5&&p>=L),F=P.filter(p=>p<=n&&(p===5||p<L));
 const E=P0.filter(p=>p<H);
 if(E.length>2)throw Error("exception count");
 const B=F.reduce((x,p)=>x*BigInt(p),1n);
 function pass(t){
  const M=B*BigInt(t);
  for(const p of P0.concat(P.includes(n+1)?[n+1]:[])){
   const q=BigInt(p),d=M%q;
   const u=new Set(Array.from({length:n},(_,i)=>(d*BigInt(i)+BigInt(i===a||i===b))%q));u.add((d*2n+1n)%q);
   if(u.size===p){if(!E.includes(p))throw Error("nonexception prime");return false;}
  }
  return true;
 }
 let t=1;while(t<=5&&!pass(t))t++;
 if(t>5)throw Error("factor");
 freq[t]=(freq[t]||0)+1;
 if(t>1)not1.push([r,n,t,...E]);
}
return {freq,first:not1.slice(0,10)}
}
const z=verify(250);
if(JSON.stringify(z)!=='{"freq":{"1":243,"2":2,"3":1},"first":[[11,55,3,29,31],[51,255,2,131],[145,727,2,367]]}')throw Error("census");
```
