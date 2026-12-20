# Minimum CRT product and phase counts after guard saturation

This continues [Hadamard's three saturated guard boards](https://github.com/eliottcassidy2000/math/blob/648c897097d45fce7da33a42c6a582e3ea3b595b/research/hadamard-gilbreath-cap-seven-arbitrary-erasures-saturated-head.md) and [Erdős's all-47 computation](https://github.com/eliottcassidy2000/math/blob/24c86b37f62d576d0e1ee37c5a5c4982bbac8b1c/research/erdos-gilbreath-cap-seven-all-47-robust-guard-linear-regimes.md). Those minimize bank cardinality or largest prime. Here we minimize the **product** and count how many distinct starting phases attain it. These are CRT certificates for prescribed relative positions, not occurrences among consecutive primes. A certified hole is composite for sufficiently large starts, and a mark remains only an unvetoed candidate.

Let H be the hole set and let c_p be the maximum nonzero safe hole count of a prime p on the head (p at most half the span). Let A be the set of head primes with c_p > 0. Every tail prime can cover exactly one hole of our choice because all offsets are even and a collision would require a difference at least 2p. Write t_1<t_2<... for the tail primes. Let r_h be a required number of distinct odd guards at hole h. Suppose there is a simultaneous maximum head assignment with loads l_h ≤ r_h. In particular, for the cohorts already checked at load three, this holds for **every** requirement vector with each r_h ≥ 3, not just constant demands. Put T=Σ_h r_h−Σ_(p in A)c_p. Assume T>0.

**Unique minimum modulus:** M=2·∏_(p in A)p·∏_(j≤T)t_j. **Unique next distinct feasible modulus:** M·t_(T+1)/t_T. Each is achievable by using a saturating head and assigning the chosen tail primes to deficits. In this setup parity is trusted and the period includes 2.

Proof: If J⊆A is omitted, the required tail count is at least T+Σ_(p in J)c_p≥T+|J|. Relative to M its price is at least t_(T+1)^|J|/∏_(p in J)p. For J≠∅ this is strictly greater than t_(T+1)/t_T because all head primes are smaller than t_T. Extra head primes of zero capacity cannot help; if present with no omitted head, each costs at least 3. For our three words t_(T+1)/t_T<3 (indeed Bertrand gives a ratio below 2 generally for consecutive primes), so such a prime cannot be the runner-up either. With no omissions or useless primes, a tail set of size >T costs at least t_(T+1) times M. For size T, sorting makes the second-cheapest choice precisely the one replacing t_T by t_(T+1). At either of the two smallest products, every selected prime must saturate its capacity and every hole must receive exactly its required count, because the total capacity equals total demand.

| Word | T at r_h=3 | Runner-up / optimum |
|---|---:|---:|
| 765154515673 | 58 | 379/373 |
| 6515451545156 | 52 | 347/337 |
| 37651545154515673 | 70 | 479/467 |

**Exact count** (same at the two products). For each choice of maximal head residues with l_h≤r_h, there are T!/∏_h(r_h−l_h)! assignments of the named tail primes. This is also the number of different CRT classes for that head choice: at each tail prime different holes have different residues, the parity is fixed, and a nonempty head mask determines its residue. Sum over all feasible head choices, once per choice. At uniform r=3 on the actual record word, the enumeration below gives **10,285,378 head choices** and **458928769474927512716331584142765768369885066068304823213703823360000000000000 CRT classes**, at either of the two products. These counts refer to one orientation. Equivalent per-modulus density is this count divided by the modulus; the runner-up has strictly lower density, by the reciprocal of the ratio in the table. No statement about maximizing density over all moduli is intended.

**Large redundancy:** for uniform r and fixed board, the induced distribution of the head among uniform optimal CRT phases tends to uniform over *all* maximal head choices. For large r the entire finite head bank is feasible. After cancelling constants in the multinomial weight, a head is weighted by ∏_h (r)_(l_h), where (r)_u is the falling factorial. All head loads have the same sum Σ c_p, so after removing that power of r, the weight is 1−C/r+O(r^−2), C=Σ_h binom(l_h,2). Normalization therefore gives total variation from uniform exactly E_uniform|C−E_uniform C|/(2r)+O(r^−2). The correction keeps the collision count rather than merely the maximum load.

### Replay for the 110-span record word

The three masks are the holes already covered at least once, twice and three times. A new mask meeting the third is rejected. At a leaf the denominator is 6^(uncovered holes) × 2^(holes covered exactly once). All arithmetic in phase totals is integral.

~~~js
function replay(){
function ladder(W){
 const Z=[0];for(const d of W)Z.push(Z.at(-1)+2*+d);
 const H=Z.at(-1),B=Array.from({length:H/2-1},(_,j)=>2*j+2).filter(j=>!Z.includes(j)),A=(1n<<BigInt(B.length))-1n;
 const P=Array.from({length:1800},(_,p)=>p).filter(p=>p>2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).every(d=>p%d));
 const C=P.filter(p=>2*p<=H).map(p=>Array.from({length:p},(_,r)=>r).filter(r=>Z.every(b=>b%p!==r)).map(r=>[p,r,B.reduce((s,b,j)=>b%p===r?s|1n<<BigInt(j):s,0n)]).filter(x=>x[2]));
 const wt=x=>{let k=0;for(;x;x&=x-1n)k++;return k;};
 const maxEach=C.map(L=>Math.max(0,...L.map(x=>wt(x[2]))));const raw=maxEach.reduce((a,b)=>a+b,0), rawNet=raw-maxEach.filter(x=>x).length;

 return {C,wt,B,P,H};}
let w="765154515673", {C,wt,B}=ladder(w); const blocks=C.filter(c=>c.length).map(c=>{const m=Math.max(...c.map(x=>wt(x[2])));return c.filter(x=>wt(x[2])===m).map(x=>x[2]);}).sort((a,b)=>wt(b[0])-wt(a[0])||a.length-b.length);const all=(1n<<BigInt(B.length))-1n,freq=new Map();let visits=0;
function go(i,A,D,T){visits++;if(i===blocks.length){let k=64*wt(all^A)+wt(A^D);freq.set(k,(freq.get(k)||0)+1);return}for(const M of blocks[i])if(!(M&T))go(i+1,A|M,D|(A&M),T|(D&M));}
go(0,0n,0n,0n);let N=0,S=0n,F=1n,Q=6n**43n;for(let j=2n;j<=58n;j++)F*=j;for(const [k,n] of freq){N+=n;S+=BigInt(n)*Q/(6n**BigInt(k>>6)*2n**BigInt(k&63));}if(F*S%Q)throw Error("noninteger");return {N,visits,phases:String(F*S/Q),numNorm:String(S),denNorm:String(Q),bins:freq.size};
}
console.log(replay());
~~~
