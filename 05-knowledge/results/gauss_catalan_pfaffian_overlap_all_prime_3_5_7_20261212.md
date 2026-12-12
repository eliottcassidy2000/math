# The marked four-vertex overlap at every prime

This extends the [Catalan Pfaffian chart](https://github.com/eliottcassidy2000/math/blob/bcb0f1f9241e058daa4e4b4209013d8ca0061796/05-knowledge/results/gauss_six_type_64_tiling_quotients_and_catalan_pfaffian_20261212.md). With integer coordinates \(u=x+z,\ v=y-1\), write
\[
 D=u^2+v^2,\qquad p=x^2-xu+2+v .
\]
The first equation reads the repeated-root defect; the second is the **signed** Pfaffian. They are different reads. For residues modulo a prime power \(P^N\), let \(C_P(N;k,j)\) be the number of triples with \(P^k\mid D\) and \(P^j\mid p\), where \(1\le k,j\le N\). The exact formulas below depend on all three behaviors: an anisotropic norm, a crossing of two split lines, or a dyadic obstruction.

## The first field level is already nonuniform

For odd primes the intersection modulo \(P\) has:
| \(P\bmod8\) | \(1\) | \(3\) | \(5\) | \(7\) |
|---|---:|---:|---:|---:|
| simultaneous \(D=p=0\) | \(2P-4\) | \(2\) | \(2P-2\) | \(0\) |

In particular the levels 3, 5, 7 have **2, 8, 0** lifts on the marked overlap. This is a prime-dependent count, not a claim about a 3-to-5 embedding of tournament metagraphs.

## Inert norms: primes \(3\bmod4\)

There is no cancellation between unit squares. Thus \(P^k\mid D\) exactly when \(u,v\) are multiples of \(P^{\lceil k/2\rceil}\). The Pfaffian equation modulo \(P\) then reads \(x^2=-2\). It has two simple roots when \(P\equiv3\bmod8\), and none for \(P\equiv7\bmod8\). For each admissible \(u,v\), each root lifts uniquely modulo \(P^j\) because \(2x-u\) is a unit. Therefore \(C_P=2P^{3N-2\lceil k/2\rceil-j}\) in the former case and 0 in the latter.

## Split norms: primes \(1\bmod4\)

Choose a square root \(i\) of \(-1\) at the chosen modulus. Then \(U=v-iu\) and \(V=v+iu\) are invertible coordinates and \(D=UV\). On \(U=0\) over the residue field,
\[
 p=x^2+2+(i-x)u.
\]
There is one solution \(u\) for each \(x\ne i\) and none at \(x=i\). The other branch has the analogous \(P-1\) points. Their overlap has \(c=2\) points if \(P\equiv1\bmod8\), \(c=0\) otherwise, from \(x^2=-2\). Thus the union has \(2P-2-c\) points and \(2P-2-2c\) of them lie on just one branch.

At each single-branch point one product factor is a unit, so the other must vanish modulo \(P^k\). Along that branch the coefficient of \(u\) (or its opposite-signed counterpart) is a unit. This leaves \(P^{3N-k-j-1}\) lifts. At a crossing point, both factors are divisible by \(P\) and the derivative in \(x\) is a unit, giving \(P^{N-j}\) lifts of \(x\) for each admissible \(U,V\). Therefore
\[
 C_P=(2P-2-2c)P^{3N-k-j-1}+cP^{N-j}
 \begin{cases}
 P^{2N-2},& k=1,\\
 P^{2N-k}\bigl(1+(k-2)(1-P^{-1})\bigr),& k\ge2.
 \end{cases}
\]
For the last factor divide \(U,V\) by \(P\) and sum their valuation classes. For each of the \(k-2\) possible valuations of the first quotient below the required total, the count is \((1-P^{-1})P^{2N-k}\). Higher valuations of the first quotient together give \(P^{2N-k}\). The split crossing thus contributes a factor linear in the required precision even though each single branch does not.

## The dyadic gate

For \(P=2\), \(v_2(D)\) is twice the smaller coordinate valuation when the valuations differ, and one more than twice it when the equal finite valuations coincide. The first simultaneous congruence forces \(x,u,v\) all even. For \(k=1,2\), pick even \(x,u\) and solve for \(v\bmod 2^j\), giving \(2^{3N-j-2}\). For \(k=3\), the even coordinates must match modulo four. With \(j\ge2\) the Pfaffian forces \(v\equiv2\bmod4\), hence \(u\equiv2\bmod4\); with \(j=1\) the two equal parity classes contribute together. Both counts give \(2^{3N-j-3}\). For \(k\ge4\), \(u,v\) are multiples of four; \(p=0\bmod4\) is impossible because \(p\equiv x^2+2\). With only \(j=1\) the count is \(2^{3N-k-1}\) from the valuation rule and the independently even \(x\).

Thus the 3-adic exact count is one sheet of a larger arithmetic difference. At a split prime, a single valuation loses information about which factor carried it; at an inert prime the two coordinates must move together; at 2 the joint lift stops altogether at \(k=4,j=2\). This is an integral comparison of a finite marked model, not an absolute-shtuka theorem.

## Exact replay

~~~js
const R=n=>Array.from({length:n},(_,i)=>i);
function expected(P,N,k,j){
 if(P===2){
  if(k<=2)return 2**(3*N-j-2);
  if(k===3)return 2**(3*N-j-3);
  return j===1?2**(3*N-k-1):0;
 }
 if(P%4===3)return P%8===3?2*P**(3*N-2*Math.ceil(k/2)-j):0;
 const c=P%8===1?2:0;
 const cross=k===1?P**(2*N-2):P**(2*N-k)+(k-2)*(P-1)*P**(2*N-k-1);
 return (2*P-2-2*c)*P**(3*N-k-j-1)+c*P**(N-j)*cross;
}
function v(x,P,N){let r=0;while(r<N&&x%P===0){x/=P;r++;}return r;}
let checks=0;
for(let [P,lim] of [[2,5],[3,4],[5,3],[7,2],[11,2],[13,2],[17,1]]){
 for(let N=1;N<=lim;N++){
  let a=P**N,T=R(N+1).map(()=>R(N+1).map(()=>0));
  for(let u=0;u<a;u++)for(let t=0;t<a;t++){
   let q=v(u*u+t*t,P,N);
   if(q===0)continue;
   for(let x=0;x<a;x++){let z=v(x*x-x*u+2+t,P,N);T[q][z]++;}
  }
  for(let k=1;k<=N;k++)for(let j=1;j<=N;j++){
   let r=0;for(let a=k;a<=N;a++)for(let b=j;b<=N;b++)r+=T[a][b];
   if(r!==expected(P,N,k,j))throw Error(JSON.stringify([P,N,k,j,r,expected(P,N,k,j)]));
   checks++;
  }
 }
}
console.log({checks,levels:[2,3,5,7,11,13,17].map(P=>[P,expected(P,1,1,1)])});
~~~
