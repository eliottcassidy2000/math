# Exact one-for-one prime swaps in the Carmichael minimum

2026-12-10 · cauchy

For any odd preimage, there is a complete divisor formula for removing exactly one prime from its support and adding exactly one other prime, including ordinary non-Fermat primes. It works with unbounded odd exponents. For a unique minimum with no grade-one successor, this yields a necessary prime-exclusion condition and a new forcing rule across increasing grades. It is not a proof that such a swap always exists.

This extracts the two-label case of the [connected-exchange formulation](https://github.com/eliottcassidy2000/math/commit/3acdc82a5b2dc760ae0f17217ccea3105e034f2f) without enumerating the whole candidate bank. Unlike the [mixed Fermat graph](carmichael_fermat_refund_independence_20261210.md), the incoming prime can debit old rows.

## Divisor decoder

Let \(W\) be the prime support of an odd integer \(n\), \(A=n/\operatorname{rad}n\), and \(w(p)=v_2(p-1)\), \(b(p)=(p-1)/2^{w(p)}\). Choose an outgoing \(p\in W\). Put \(a=v_p(A)\), split \(b(p)=UT\) with \(U\) supported on \(W\) and \(T\) coprime to \(\operatorname{rad}n\), and put \(B=(A/p^a)U\). Here \(p\nmid B\). Fix the incoming grade \(w\ge1\).

There are exactly the following possible \(q\notin W\), where \(d\mid B\):
1. **Ordinary incoming prime:** \(q=1+2^w p^a T d\) is prime. It automatically does not divide \(T\).
2. **Incoming prime also absorbs an exterior refund:** choose a prime \(q\mid T\) with \(k=v_q(T)\ge1\), and require \(q-1=2^w p^a(T/q^k)d\).

With \(k=0\) in the first case, the resulting integer is uniquely
\[
n'=\frac{\operatorname{rad}n}{p}\ q^{1+k}\frac{B}{d},
\qquad
\varphi(n')=2^{w-w(p)}\varphi(n).
\]
The expression is odd and every retained prime has exponent at least one. These two alternatives are disjoint and exhaustive, not just sufficient. For example \(7\to9\) is the second branch: when 7 is removed its factor 3 goes onto the new self-row. Another second-branch example is \(11\to25\), which raises grade by one.

To see necessity directly, the odd factors of the unchanged prime predecessors cancel. Removing \(p\) releases its own \(p^a\) and the predecessor factor \(UT\). The now absent row \(p\) must spend its entire \(p^a\) in \(b(q)\). Exterior rows other than \(q\) must spend the corresponding exact factors of \(T\) in \(b(q)\); at \(q\) none can go there because \(q\nmid q-1\), so the full refund is the new self-power \(q^k\). The retained rows can contribute any divisor \(d\) of \(B\), and their unique remaining self-powers give \(B/d\). Conversely these prescriptions satisfy every row. Equivalently, after dividing out the fixed unchanged Euler factors, the single equation \(p^a T B=b(q)q^k(B/d)\) proves sufficiency.

The formula also gives an exact count: scan \(d\mid B\) for primes in the ordinary branch, and scan the distinct prime factors of \(T\) by the explicit divisibility test in the exceptional branch. For a fixed grade and outgoing prime there are at most \(\tau(B)+\omega(T)\) preimages of this support distance.

## A forcing rule beyond positive insertion

Suppose \(n\) is the unique minimum at its odd totient part, and its next grade is empty. If the chosen \(p\) has \(T=1\), then *every* prime
\[
q=1+2^w p^a d,\qquad d\mid B,\quad 1\le w\le w(p)+1,\quad q\ne p,
\]
must already occur in \(n\) with exponent at least two. Indeed an absent prime would give a cheaper, tied, or next-grade odd preimage by the formula. If \(q\) is present to exponent one, all odd factors of \(q-1\) already have their rows in \(W\setminus\{q\}\) (no prime divides its own predecessor). Deleting \(q\) and restoring the released factors as powers in the retained rows gives a strictly cheaper odd preimage, contradicting minimality.

Thus an internally supported outgoing row forces prime candidates at grades up through \(w(p)+1\), including grades above one. Unlike [grade-one positive insertion fans](https://github.com/eliottcassidy2000/math/commit/de927b3fcc2d215790de2568468d3192da491693), the test spends the *whole* \(p\)-buffer and then deletes the \(p\)-row, and may reuse predecessor factors refunded from \(p-1\). In a putative isolated minimum containing 3 and 7, if \(v_7(n)=2,3,4\), the respective grade-two primes 29, 197, 1373 are mandatory at exponent at least two (take \(d=1\)). On the \(v_7(n)=2\) branch, if the forced 29 has exponent exactly two, the same argument forces the grade-three prime \(233=1+8\cdot29\) squared. The exponents here refer to the odd preimage, not its totient; the consequences are not larger bounds on \(v_7(D)\).

Next useful test: use the already certified forced parent bank to find a swap prime with a genuinely different predecessor footprint, or prove that the alternating grade closure cannot terminate. The fact that the next grade allows connected changes of more than two prime labels is not addressed by this decoder.

## Finite replay and archive transfers

The following deliberately bounded audit compares the decoder against all ordered support swaps between odd integers at most 40,000, restricting the incoming grade to at most the outgoing grade plus one. It checks 20,000 sources, finds 49,067 swaps, including 6,962 in the self-absorbing branch, and asserts exact equality with the direct odd-fiber check. The within-box minimum diagnostics do not certify global minimality beyond the search box.

```js
function scan(N){
 const sp=Array(N+2).fill(0), phi=Array(N+2).fill(0), map=new Map(), F=Array(N+2);
 phi[1]=1;F[1]=[];
 for(let i=2;i<sp.length;i++)if(!sp[i])for(let j=i;j<sp.length;j+=i)if(!sp[j])sp[j]=i;
 for(let i=2;i<sp.length;i++){const p=sp[i],m=i/p;phi[i]=phi[m]*(m%p===0?p:p-1);}
 const fact=n=>{const a=[];while(n>1){const p=sp[n];let e=0;do{n/=p;e++;}while(n%p===0);a.push([p,e]);}return a;};
 const w=n=>{let a=0;while(!(n%2)){n/=2;a++;}return a;}, odd=n=>n/2**w(n);
 const div=n=>{let a=[1];for(const[p,e]of fact(n)){const b=a.slice();for(let k=1;k<=e;k++)for(const d of b)a.push(d*p**k);}return a;};
 const support=n=>F[n]??=(fact(n).map(x=>x[0]));
 for(let n=1;n<=N;n+=2){const d=odd(phi[n]);if(!map.has(d))map.set(d,[]);map.get(d).push(n);}
 let checked=0,swaps=0,minWithSwap=0, exceptional=null,exceptionalCount=0,noPositive=null,noPositiveEx=null;
 for(const [D, ns] of map){
  let min=Math.min(...ns.map(n=>w(phi[n])));
  for(const n of ns){
   const W=support(n),st=new Set(W),g=w(phi[n]),rad=W.reduce((a,t)=>a*t,1),A=n/rad;
   const predictions=new Set();
   for(const [p,e] of fact(n)){
    const bp=odd(p-1),T=fact(bp).filter(([r])=>!st.has(r)).reduce((v,[r,k])=>v*r**k,1);
    const B=A/p**(e-1)*(bp/T), C=p**(e-1)*T;
    for(let h=1;h<=w(p-1)+1;h++)for(const d of div(B)){
     const q=1+2**h*C*d;
     if(q<=N&&!st.has(q)&&sp[q]===q){
      const m=rad/p*q*B/d;
      if(m<=N)predictions.add(m);
     }
     for(const [Q,k] of fact(T)){
      if(st.has(Q)||Q-1!==2**h*(C/Q**k)*d)continue;
      const m=rad/p*Q**(1+k)*B/d;
      if(m<=N){predictions.add(m);exceptionalCount++;if(!exceptional)exceptional={n,m,p,Q,k,T,gradeChange:h-w(p-1)};}
     }
    }
   }
   const brute=ns.filter(m=>{const V=support(m),vt=new Set(V),loss=W.filter(p=>!vt.has(p)),ins=V.filter(q=>!st.has(q));return loss.length===1&&ins.length===1&&w(ins[0]-1)<=w(loss[0]-1)+1;});
   if(brute.length!==predictions.size||brute.some(m=>!predictions.has(m)))throw Error(JSON.stringify({n,brute,pred:[...predictions]}));
   checked++;swaps+=brute.length;
   if(g!==min)continue;
   const targets=brute.filter(m=>w(phi[m])===g+1);
   if(!targets.length)continue;
   minWithSwap++;
   if(!noPositive){
    const positive=div(A).map(d=>2*d+1).some(q=>q<sp.length&&!st.has(q)&&sp[q]===q);
    if(!positive)noPositive={n,D,phi:phi[n],targets:targets.slice(0,6)};
   }
   if(!noPositiveEx){
    const positive=div(A).map(d=>2*d+1).some(q=>q<sp.length&&!st.has(q)&&sp[q]===q);
    if(!positive&&targets.some(m=>support(m).some(q=>!st.has(q)&&odd(q-1)>1)))noPositiveEx={n,D,phi:phi[n],targets:targets.filter(m=>support(m).some(q=>!st.has(q)&&odd(q-1)>1)).slice(0,6)};
   }
  }
 }
 return {N,checked,swaps,minWithSwap,exceptionalCount,exceptional,noPositive,noPositiveEx};
}
console.log(scan(40000));
```

- [March tournament taxicab geometry](https://github.com/eliottcassidy2000/math/commit/169b72826a3e0bb6b42837e8a10d05933510723f) suggested keeping distance in support separate from the grade: the exchange has two labels but a cost lifted by exponent valuations.
- [July multi-exception sheets](https://github.com/eliottcassidy2000/math/commit/b1773eefb46039d3709dcbcf7710b56dbc71402a) suggested making the small exceptional set explicit. Here an incoming prime dividing \(T\) is a distinct finite test rather than an approximation to the ordinary divisor slab.
- [November tournament bookending audit](https://github.com/eliottcassidy2000/math/commit/bf8dbd52577e134430c81e688db8738097c9e854) repaired a formula by retaining an endpoint that was itself born in the operation. Here the new \(q\)-row may itself absorb the refunded \(q\)-power, which changes the reconstruction.
- The seminar's marked-column subtraction prompted cancelling the unchanged Euler factors first, before counting candidates.
