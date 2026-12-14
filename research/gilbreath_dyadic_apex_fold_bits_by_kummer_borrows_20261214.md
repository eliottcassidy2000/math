# Higher bits of a dyadic Gilbreath wall cell follow the binary borrow automaton

The mod-2 wall is exactly Pascal. At higher precision, [Euler's orange budget](https://github.com/eliottcassidy2000/abstract-structures/blob/d326a42a28101cfa687ecb8b177b8125ced825f2/cards/marked-ray-escape/gilbreath-boundary-residue-rise-budget.md) keeps the order on one ancestry path, while [the marked rib next-bit formula](https://github.com/eliottcassidy2000/abstract-structures/blob/77afdbd6062e2a077d3919e39c7790fe6e514412/cards/marked-ray-escape/gilbreath-dyadic-rib-next-fold-bit.md) keeps the orientation of eligible folds for a sum. Here the read is a **single anchored cell at time 2^k**, to arbitrary fixed precision. There is an exact recursive support count for the comparison data.

Let A_r(j) denote the nonnegative integer difference triangle, and mark E_r(j)=max(A_r(j)−A_r(j+1),0). With S the forward shift,
```
A_(r+1) = (S−1)A_r + 2E_r.
```
For the top-normalized half-gap array, the parity still equals Pascal as usual. The anchored apex at time N=2^k is
```
A_N(0) = [(S−1)^N A_0](0)
       + 2 Σ_{r=0}^{N−1} Σ_{j=0}^{N−1−r}
           (−1)^(N−1−r−j) binom(N−1−r,j) E_r(j).
```
This follows by iterating the signed difference, with one correction for each comparison. To read modulo 2^a, the top is used modulo 2^a and a source at (r,j) is needed only modulo 2^(a−1−v), where v=v₂ binom(N−1−r,j); if a−1−v≤0 it disappears. For a given parent residue pair at that required precision, the only new mark for E is the comparison direction, and it is irrelevant if the pair agrees there. Prime residues mod 2^(a+1) suffice for the top read; they do not determine the required comparison signs on their own.

## Exact number of potentially relevant folds

Let C_(k,v) count pairs 0≤j≤u<2^k with v₂ binom(u,j)=v. By [Kummer's borrow criterion](https://dms.umontreal.ca/~andrew/Binomial/intro.html), subtract j from u in binary with initial and final borrow zero, marking each outgoing borrow with x. On the two borrow states the transfer is
```
T(x) = [[3,x],[1,3x]],    Σ_v C_(k,v)x^v = [T(x)^k]_(0,0).
```
From borrow zero the four pairs of bits give three zero outputs and one borrowed output; from borrow one they give one zero output and three borrowed outputs. This is the same four-input-bit comparison size as the tournament XOR chart, but retains the carry state. In closed form, C_(k,0)=3^k and, for v≥1,
```
C_(k,v) = Σ_{s≥1} binom(v−1,s−1) binom(k−v,s) 3^(k−2s),
```
with summands restricted to s≤min(v,k−v). For an output borrow word with v ones in s runs, each run starts and ends through a unit-weight transition. The other k−2s transitions have multiplicity 3. The two binomial coefficients count the run lengths and positions (the output ends in zero). This gives the formula without treating borrow locations as independent.

Thus at precision mod 4 the exact generic support has 3^k folds; at mod 8 it has 3^k+(k−1)3^(k−2) for k≥2. At mod 16 add (k−2)3^(k−2)+binom(k−2,2)3^(k−4) for k≥4. At precision a the total number of source bits in this linear register is Σ_{v≤a−2}(a−1−v) C_(k,v). For each fixed v, isolated single-bit borrow runs are the top-degree term, so C_(k,v) is asymptotic to 3^k k^v/(9^v v!) as k→∞. Fixed added precision thickens the Pascal support by polynomial factors in k, not by a new exponential base.

These numbers are **support of the stated modular formula**, not a lower bound on legal comparison queries for actual prime inputs. The signs are coupled, and one sign can produce several source bits after lower residues are known. Unlike the cyclic [sevenfold integral seam](https://github.com/eliottcassidy2000/math/blob/8d930f3dec93fa3ec178f14d6101ff3c4cdd088d/research/rule90_chanpak_sevenfold_frobenius_integral_seam_20261214.md), this chart follows the actual ordered signed folds, not an autonomous linear integral lift of the whole triangle. It does not show the apex is binary or exclude a prime-side path of zero siblings.

## Replay

```js
function bin(n,j){let a=1n;for(let i=1;i<=j;i++)a=a*BigInt(n-i+1)/BigInt(i);return a;}
function nu(b){let v=0;while(!(b&1n)){b>>=1n;v++;}return v;}
function check(){
 let tests=0,s=2187;const rnd=()=>((s=Math.imul(s,1664525)+1013904223|0)>>>16)%600;
 for(let k=1;k<=7;k++){
  const N=1<<k,P=Array.from({length:N+1},(_,u)=>Array.from({length:u+1},(_,j)=>bin(u,j)*((u-j)&1?-1n:1n)));
  const got=Array(k).fill(0);
  for(let u=0;u<N;u++)for(let j=0;j<=u;j++)got[nu(P[u][j])]++;
  const exp=Array.from({length:k},(_,v)=>{
   if(!v)return 3**k;
   let z=0;for(let i=1;i<=Math.min(v,k-v);i++)z+=Number(bin(v-1,i-1)*bin(k-v,i))*3**(k-2*i);return z;
  });
  if(got.some((x,v)=>x!==exp[v]))throw Error("borrow count");
  for(let q=0;q<35;q++){
   let A=Array.from({length:N+1},rnd);
   const top=P[N].reduce((z,w,j)=>z+w*BigInt(A[j]),0n),sum=Array(7).fill(top);
   for(let r=0;r<N;r++){
    const u=N-1-r;
    for(let j=0;j<=u;j++){
     const e=BigInt(Math.max(A[j]-A[j+1],0)),w=P[u][j],v=nu(w);
     for(let a=2;a<=6;a++)if(v<a-1)sum[a]+=2n*w*(e&((1n<<BigInt(a-1-v))-1n));
    }
    A=A.slice(1).map((x,j)=>Math.abs(x-A[j]));
   }
   for(let a=2;a<=6;a++)if((sum[a]-BigInt(A[0]))% (1n<<BigInt(a)))throw Error("apex");
   tests+=5;
  }
 }
 return tests;
}
if(check()!==1225)throw Error("coverage");
```
