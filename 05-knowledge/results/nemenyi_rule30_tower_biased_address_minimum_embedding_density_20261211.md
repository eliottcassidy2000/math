# Fair IID addresses uniquely minimize the Rule 30 tower embedding density

The [fair-address two-state clock](https://github.com/eliottcassidy2000/math/commit/4627cfe43f6021e33c9ccd33d0ff5790bc9f9416) gives optimum density \(7/10\). It is also the **unique minimum over all independent IID source and target biases**. The asymmetric biases have an exact three-state clock. This is still an embedding between the abstract towers, not of their countable limits into the physical Rule 30 fold.

Let \(p,q\) be the probabilities of the block \(AB\) in the source and target respectively (otherwise \(BA\)). Set \(a=2p-1,\ b=2q-1\). The maximum almost-sure target density of an embedding is
\[
 \rho(a,b)
 =2\,\frac{49+14b^2+b^4-a^2(1-b^2)^2}
 {140+20b^2-12a^2-20a^2b^2-4ab(1-a^2)(1-b^2)}.
\]
For example a constant source and fair target give \(3/4\), whereas a fair source and constant target give \(4/5\). The density is directional.

## Biased boundary clock

The greedy embedding finds every prescribed source prefix as early as possible, by induction on its individual letters. At the start of a source pair, the unseen target starts at a fresh pair boundary \(B\) or at a known leftover letter \(M_x\), \(x=0,1\). Use \(p_x,q_x\) for the respective probabilities that a fresh pair starts at \(x\), and write \(A=p_0q_0+p_1q_1\), \(Q=q_0q_1\). Counting inspected target slots as the exponent of \(z\), the transfer rows are
\[
\begin{array}{c|cc}
 &B&M_x\\\hline
 B&A z^2+Qz^4&p_xq_{1-x}^2z^3
\end{array}
\qquad
\begin{array}{c|ccc}
 &B&M_x&M_{1-x}\\\hline
 M_x&Az^3+p_{1-x}Qz^5&p_xq_{1-x}z^2&p_{1-x}q_x^2z^4 .
\end{array}
\]
At a fresh boundary, either the first pair agrees, or the greedy match inspects its second letter before moving to a new pair. At a leftover, either consume it as the first match or discard it and search from a fresh boundary. These are all the possibilities. Only at special biases can the two leftovers be lumped without retaining their identity.

At \(z=1\), write \(P\) for the transition matrix, and \(\mu_i\) for the row mean of the consumed-slot count. Let \(W_i\) be the three unnormalized stationary weights, for example \(W_B=P_{M_0,B}P_{M_1,B}+P_{M_0,B}P_{M_1,M_0}+P_{M_0,M_1}P_{M_1,B}\). Expanding the corresponding two-edge expressions gives
\[
 64\sum_i W_i=49+14b^2+b^4-a^2(1-b^2)^2,\qquad
 64\sum_i W_i\mu_i
 =140+20b^2-12a^2-20a^2b^2-4ab(1-a^2)(1-b^2).
\]
When \(A>0\), every state can return to \(B\), and the bounded increments have almost-sure mean \(\sum_i W_i\mu_i/\sum_i W_i\) by the finite-state law and bounded martingale differences. Each source pair covers two slots, so invert this mean to get the asserted density. When \(A=0\), both addresses are constant opposite blocks and one initial slot shift matches all later slots; the formula still gives one. Greedy prefix optimality makes the result an upper bound on every competing embedding for almost every realization.

## Strict minimality of fair–fair

Call the numerator *inside the factor 2* \(D\) and the denominator \(E\). The gap from \(7/10\) has the sign of
\[
 20D-7E=4\bigl(16a^2+35b^2+45a^2b^2
           +5b^4(1-a^2)+7ab(1-a^2)(1-b^2)\bigr).
\]
The last term is bounded below by \(-7|ab|\ge-7(a^2+b^2)/2\); the other nonlinear even terms are nonnegative. Thus equality is possible only at \(a=b=0\), where the density is \(7/10\).

## Exact dyadic replay

All arithmetic in this replay is exact for the tested binary fractions. Enumerate the local source bit and three target bits, check the three transfer rows, and verify the rational formula on the \(17\times17\) dyadic grid. Expected: 13,872 local controls.

~~~js
function clock(p,q){
 const P=[p,1-p],Q=[q,1-q],A=p*q+(1-p)*(1-q),B=q*(1-q);
 const R=Array.from({length:3},()=>[]);
 function add(i,j,k,w){if(w)R[i].push([j,k,w]);}
 add(0,0,2,A);add(0,0,4,B);
 for(let x=0;x<2;x++){
  add(0,1+x,3,P[x]*Q[1-x]**2);
  add(1+x,1+x,2,P[x]*Q[1-x]);add(1+x,2-x,4,P[1-x]*Q[x]**2);
  add(1+x,0,3,A);add(1+x,0,5,P[1-x]*B);
 }
 return R;
}

function verify(){
 let obs=0;
 for(let i=0;i<=16;i++)for(let j=0;j<=16;j++){
  const p=i/16,q=j/16,R=clock(p,q),M=R.map(L=>{const v=[0,0,0];for(const [j,k,w] of L)v[j]+=w;return v;});
  const [a,b,c]=M,W=[b[0]*c[0]+b[0]*c[1]+b[2]*c[0],a[1]*c[0]+a[1]*c[1]+a[2]*c[1],a[2]*b[0]+a[1]*b[2]+a[2]*b[2]];
  const Z=W.reduce((x,y)=>x+y,0),L=R.reduce((s,r,i)=>s+W[i]*r.reduce((t,[j,k,w])=>t+k*w,0),0);
  const x=2*p-1,y=2*q-1;
  if(64*Z!==49+14*y*y+y**4-x*x*(1-y*y)**2||
     64*L!==140+20*y*y-12*x*x-20*x*x*y*y-4*x*y*(1-x*x)*(1-y*y))
    throw Error("formula");
  for(let s=0;s<3;s++){
   let F=Array.from({length:3},()=>Array(6).fill(0)),G=F.map(a=>a.slice());
   for(const [v,k,w] of R[s])F[v][k]+=w;
   for(let mask=0;mask<16;mask++){
    let seq=s?[s-1]:[],w=(mask&1)?1-p:p;
    for(let a=1;a<4;a++){const b=mask>>a&1;seq.push(b,1-b);w*=b?1-q:q;}
    let k=0,b=mask&1;while(seq[k++]!==b){}while(seq[k++]===b){}
    let l=k-(s?1:0);G[l&1?seq[k]+1:0][k]+=w;obs++;
   }
   if(JSON.stringify(F)!==JSON.stringify(G))throw Error("word replay");
  }
 }
 return obs;
}
console.log(verify());
~~~
