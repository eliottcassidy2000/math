# Lag 44 retains a nonuniform nine-residue mixture when endpoints are freed

For the dominant **time-code component** of
[Hadamard's lag-44 transfer](https://github.com/eliottcassidy2000/math/commit/5ebbca7141a5a57ba817115d8c0ebd88b2273c39),
the marked-to-marked span-nine law does not turn into a simple
span-one Gaussian on freeing the endpoints. All nine residues
appear, but with different asymptotic weights.

Let \(\rho^{-19}+\rho^{-56}=1\). Choose a uniformly random length
\(n\) path in that directed component with arbitrary start
and end states, observing the newly read bit on each edge.
For each distinct starting state \(u\), there is a unique
first path to the mark (empty if already marked).
Let \(\ell_u,k_u\) be its length and ones count. For an exit
take any path from the mark ending before the first return,
including the empty one; index these prefixes as paths, not
just their endpoint states. Let \(\ell'_v,k'_v\) be the exit
length and ones count. Define on \(\mathbb Z/9\)
\[
 A_i=\sum_{k_u\equiv i}\rho^{-\ell_u},\qquad
 B_i=\sum_{k'_v\equiv i}\rho^{-\ell'_v},\qquad
 \pi_i=\frac{(A*B)_i}{(\sum A_i)(\sum B_i)}.
\]
For \(n\) large every path goes through the mark, so splitting
at the first and last visit puts exactly one entrance and
one exit around its marked-to-marked middle. The middle is
a concatenation of the 19- and 56-tick loops, with nine and
27 ones. Its ones count is always 0 mod 9. The renewal count
at length \(m\) is asymptotic to
\(\rho^m/(19\rho^{-19}+56\rho^{-56})\): the reciprocal generating
function \(1/(1-z^{19}-z^{56})\) has that simple dominant pole,
and no other pole on the same circle by coprimality.
Consequently the residue of the full path converges to \(\pi\).

More precisely if \(k-\mu n=O(\sqrt n)\), the local probability
is the usual centered Gaussian density per unit lattice site
times \(9\pi_{k\bmod9}(1+o(1))\), uniformly on bounded
standardized windows. This follows from Hadamard's exact
binomial local law for the middle, since the finitely many
boundary lengths and counts are bounded. The same formula
works with specified entrance/exit weights by inserting them
in the two sums. It does **not** identify the physical full
strip's entrance and exit weights with the unweighted time-code
ones: transient paths and initial read bits need their own
boundary factors.

The two words share some internal states, so deduplicate
entrances only. There are 65 distinct states. The numerical
mixture, in residue order, is approximately
\[
 (.137652,\ .114392,\ .105270,\ .125170,\ .102416,\
   .091941,\ .115999,\ .103159,\ .104000).
\]
In particular residue zero is not uniform. For a short exact
certificate, test \(\rho\in[1.0205345069,1.0205345071]\) by
the sign of \(Q^{19}P^{37}+Q^{56}-P^{56}\) at each rational
endpoint \(P/Q\), then bound the positive powers of
\(\rho^{-1}\) in the sums by endpoint substitution. Even loose
rounding gives \(0.137<\pi_0<0.139\).
All residues have positive weight since the shortest exit
loop visits prefix counts \(0,\ldots,8\).

~~~js
const words=[
 "0100001101111001100",
 "11010100000001011111000110011110011000100001101111001100"
];
function ledgers(rho){
 const A=Array(9).fill(0), B=Array(9).fill(0);
 A[0]=B[0]=1;
 const root=424712,seen=new Set([root]);
 for(const word of words){
   let state=root,k=0;
   for(let j=1;j<word.length;j++){
     const bit=+word[j-1];k+=bit;state=(state>>>1)|(bit<<20);
     B[k%9]+=rho**(-j);
     if(!seen.has(state)){
       seen.add(state);A[(9-k%9)%9]+=rho**(-(word.length-j));
     }
   }
 }
 if(seen.size!==65)throw Error("state census");
 return A.map((_,i)=>A.reduce((s,x,j)=>s+x*B[(i-j+9)%9],0));
}
const Q=10n**10n;
const sign=P=>Q**19n*P**37n+Q**56n-P**56n;
if(sign(10205345069n)<=0n||sign(10205345071n)>=0n)
 throw Error("wrong rho interval");
const lo=ledgers(1.0205345071),hi=ledgers(1.0205345069);
const sum=x=>x.reduce((a,b)=>a+b,0);
if(!(lo[0]/sum(hi)>.137&&hi[0]/sum(lo)<.139))
 throw Error("no separation from uniform");
~~~
