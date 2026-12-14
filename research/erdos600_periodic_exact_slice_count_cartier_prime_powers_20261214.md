# Count an entire exact-score slice on a binary-length periodic wire modulo prime powers

The [periodic Euler ledger](https://github.com/eliottcassidy2000/math/blob/f96cca1dd52a48ba7f7f0be992a2f8ad2f707e98/research/erdos600_exact_score_periodic_wires_euler_transition_counts_20261214.md) solves exact decision and witness recovery. A last-exit formula can count sign words for a *specified* ledger. There is also a direct modular counter over **all** ledgers meeting the same exact balance and score: put the wire's transfer matrix inside a rational generating function and section its exact coefficient one digit at a time.

**Result.** Fix the number of phases, the sign alphabet size, the numerical range of the full marked step charges, and a prime power \(\ell^\alpha\). The number of sign words at an exact supplied balance and an exact supplied score, reduced modulo \(\ell^\alpha\), can be computed in time polynomial in the binary lengths of the wire and targets, without expanding it. The parameter dependence is explicit in the polynomial working box below. A bounded number of periodic blocks, with binary lengths and finitely many marked connectors, is handled the same way. This is neither exact-integer counting nor deciding feasibility from a zero residue.

## Transfer with the exact signed charges

Form the phase/sign states of the Euler decoder. An arc remembers its source sign and its exact unary-plus-pair score contribution; it charges the source state once. Add a common nonnegative shift to each of the two charge coordinates large enough to make every allowed arc's two shifted charges nonnegative. For a requested edge length \(L\), this adds \(L\) times the shift to its target; the final vertex's unary charge is handled separately by conditioning on that sign. Negative adjusted indices yield count zero. For a cycle use phase-zero starting states and return to that state, with no duplicate terminal charge; the starting position of the wire is distinguished.

Write \(M(x,y)\) for the weighted transition matrix with monomial \(x^u y^v\) recording the shifted charges. For any fixed start \(i\) and finish \(j\), the joint generating function is
\[
F(z,x,y)=\bigl[(I-zM(x,y))^{-1}\bigr]_{ij}=\frac{P(z,x,y)}{Q(z,x,y)}.
\]
Here \(Q=\det(I-zM)\) has constant term one. The desired count is the coefficient at \((L,\text{shifted balance},\text{shifted score})\). This sums over all sign words, without grouping by arc multiplicities or computing a separate last-exit determinant for each ledger. Boundary states are few enough to enumerate and sum. Multiple blocks use separate length variables and common charge variables; multiply their resolvent entries over compatible boundary states. Isolated connectors contribute monomials and boundary charges, not long series.

## A fixed polynomial working box

Apply the multivariate [Rowland–Yassawi Cartier method](https://numdam.org/item/JTNB_2015__27_1_245_0/). Set \(b=\ell^{\alpha-1}\). The elementary Frobenius lift
\[
Q(\mathbf x)^{\ell b}\equiv Q(\mathbf x^\ell)^b\pmod{\ell^\alpha}
\]
follows by starting with the characteristic-\(\ell\) congruence and raising to the \(\ell\)-th power \(\alpha-1\) times, each time improving the modulus by at least a factor \(\ell\).

For a digit vector \(\mathbf d\in\{0,\ldots,\ell-1\}^m\), the section \(C_{\mathbf d}\) retains exponents congruent to that vector and maps \(\mathbf e\) to \((\mathbf e-\mathbf d)/\ell\). Start with numerator \(P Q^{b-1}\) over denominator \(Q^b\). One least-significant-digit step changes the numerator by
\[
P_{\rm cur}\longmapsto C_{\mathbf d}\bigl(P_{\rm cur}Q^{(\ell-1)b}\bigr),
\]
leaving the denominator \(Q^b\) unchanged modulo \(\ell^\alpha\). Indeed replace \(Q^{\ell b}\) in the denominator by \(Q(\mathbf x^\ell)^b\) after multiplying the numerator by \(Q^{(\ell-1)b}\), and move the substituted denominator through the section. After reading the simultaneous digits of the target indices, return the constant coefficient of the current numerator, since \(Q(0)=1\).

In coordinate \(j\), let \(D_j\) be at least both the initial numerator degree and \(b\deg_jQ\). The numerator never grows beyond \(D_j\): a step has degree at most \(\lfloor(D_j+(\ell-1)b\deg_jQ)/\ell\rfloor\). Thus a dense representation has at most \(\prod_j(D_j+1)\) numerator coefficients, and a similarly bounded temporary multiplication by the fixed polynomial. There are only \(O(1+\log_\ell \max(\text{target indices}))\) steps. This method need not construct the entire Cartier automaton. All degrees of the transfer numerator and denominator depend on the states and numerical charge bounds, not on the unfolded length; determinants can be computed division-free.

## Separated physical weights need not be small

Suppose a step instead has bounded signed *register* charges \(c_e\in\mathbf Z^t\), and the possibly enormous physical score is the dot product of their sum with a given binary weight vector. When the exact score pins one register-sum vector inside its elementary length-dependent coordinate box, run the same counter with \(t\) charge variables at that target. This works for separated no-carry place values even when they are exponentially large. More generally, for fixed \(t\) one can check uniqueness of the candidate in the box by fixed-dimensional integer programming (coordinate minima and maxima), or sum over a supplied bounded list of candidates. The basic counter does not remove numerical-score dependence for unrestricted large arc charges whose target has many possible register vectors.

The [transition-pool grammar atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/b3bd182f2c112e75594b22444ef4a730567624da/abstract-concepts/repeated-production-flow-versus-binary-multiplicity.md) distinguishes a single witness ledger from its many realizations. Here the transfer series sums both levels first, and the arithmetic section preserves the exact requested index rather than reducing the scores themselves.

## Replay: length, number of marks, and adjacent marked pairs

For a binary word, track its number of 1s and the number of consecutive 11 pairs, starting with previous bit 0. The transfer \(\left(\begin{smallmatrix}1&x\\1&xy\end{smallmatrix}\right)\) gives \(P=1+zx-zxy\) and \(Q=1-z-zxy+z^2xy-z^2x\). The replay checks 1,425 exact coefficient queries against literal words modulo 2, 4, 8, 3 and 9. It also queries length \(10^{30}+7\) modulo 8 without unfolding: one marked bit and no marked pair has residue 7, and the all-marked word has residue 1.

~~~js

function run(pr,a){
const mod=pr**a,power=pr**(a-1), norm=x=>((x%mod)+mod)%mod;
const poly=els=>new Map(els.map(([x,y,z,c])=>[`${x},${y},${z}`,norm(c)]));
function times(A,B){
 const out=new Map();
 for(const [a,c] of A)for(const [b,d] of B){if(!c||!d)continue;const aa=a.split(',').map(Number),bb=b.split(',').map(Number);
  const k=aa.map((x,i)=>x+bb[i]).join(',');const t=norm((out.get(k)||0)+c*d);if(t)out.set(k,t);else out.delete(k);}
 return out;}
const one=poly([[0,0,0,1]]);
function pow(A,n){let R=one;for(;n;n>>=1){if(n&1)R=times(R,A);if(n>1)A=times(A,A);}return R;}
const Q=poly([[0,0,0,1],[1,0,0,-1],[1,1,1,-1],[2,1,1,1],[2,1,0,-1]]);
const P=poly([[0,0,0,1],[1,1,0,1],[1,1,1,-1]]);
const init=times(P,pow(Q,power-1)),fac=pow(Q,(pr-1)*power);
return function coeff(n,k,s){
 let N=[BigInt(n),BigInt(k),BigInt(s)], A=init;
 while(N.some(Boolean)){const d=N.map(x=>Number(x%BigInt(pr)));N=N.map(x=>x/BigInt(pr));
  const C=new Map();for(const [v,c] of times(A,fac)){const e=v.split(',').map(Number);
   if(e.every((x,j)=>x%pr===d[j]))C.set(e.map((x,j)=>(x-d[j])/pr).join(','),c);}
  A=C;if(!A.size)return 0;
 }
 return A.get("0,0,0")||0;
};
}
let checked=0;
for(const [p,a] of [[2,1],[2,2],[2,3],[3,1],[3,2]]){
 const mod=p**a,f=run(p,a);
 for(let n=0;n<=8;n++){const tab=Array.from({length:n+1},()=>Array(n+1).fill(0));
  for(let m=0;m<1<<n;m++){let k=0,s=0,z=0;for(let i=0;i<n;i++){const b=m>>i&1;k+=b;s+=z*b;z=b;}tab[k][s]++;}
  for(let k=0;k<=n;k++)for(let s=0;s<=n;s++){if(f(n,k,s)!==tab[k][s]%mod)throw Error([p,a,n,k,s]);checked++;}
 }
}
const L=10n**30n+7n, f=run(2,3);
if(f(L,1,0)!==Number(L%8n)||f(L,L,L-1n)!==1)throw Error("large");
console.log({checked,L:String(L),oneMarked:f(L,1,0)});

~~~
