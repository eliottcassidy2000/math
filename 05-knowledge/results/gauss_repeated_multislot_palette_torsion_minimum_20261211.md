# Repeating a Gaussian palette read forces torsion, and can change the optimal period

[Fermat's first nonscalar repeated-palette calculation](https://github.com/eliottcassidy2000/math/blob/04a07005439938cba5926d161a0e4554a9433dab/05-knowledge/results/fermat_repeated_palette_first_nonscalar_smith_layer_20261211.md) tracks individual elementary exponents for powers of one quantum integer. Here is a different all-depth invariant: the total torsion order for *any* squarefree cyclotomic scalar raised to any power. It gives an obstruction and a finite optimization rule for repeated multi-slot reads. It does not assert the full elementary exponents in deep repeated cases; [Weil's concurrent recursion](https://github.com/eliottcassidy2000/math/commit/5cbe9e6044e141695bb683189040cdc993149cb5) supplies those exponents for the coupled identity branch of a single quantum integer.

Let \(P(q)=\prod_{d\in S}\Phi_d(q)\) with distinct indices. Use \(P^r\) on the m-cycle. At p, write \(m=p^h w\), \(p\nmid w\). For each \(u\mid w\) let \(E=\{e:up^e\in S\}\), \(J=\{0,\ldots,h\}\cap E\), \(K=\{0,\ldots,h\}\setminus E\), \(a=|\{e\in E:e>h\}|\), and \(b=\sum_{f\in K}\varphi(p^f)\). The contribution to the torsion-order valuation is exactly
\[
 \boxed{\ \varphi(u)\left[rab+(r-1)\sum_{e\in J,\ f\in K}\varphi(p^{\min(e,f)})\right].\ }
\]
The free rank is \(\sum_{d\in S,d\mid m}\varphi(d)\), independent of r. Apply separately to each Gaussian block of [the integral multi-slot diagonal](gauss_all_width_cyclic_palette_diagonal_transport_20261211.md). This extends the determinant invariant in [Euler's repeated quantum-integer read](https://app.slack.com/archives/C0CR5PHT4LR/p1797007720512739) by preserving the prime-to-p sector and any pattern of occupied phases.

## Proof and exact change with clock depth

Let D be the common monic divisor of P and \(q^m-1\). Write \(P=DA\), \(q^m-1=DB\). Multiplication by D identifies the finite part of the quotient by \((P^r,q^m-1)\) with the quotient by \((D^{r-1}A^r,B)\); the remaining quotient is the free lattice of the polynomial D. Work over an unramified p-adic extension separating the w-th roots, as in [the unpowered stability proof](gauss_multislot_palette_torsion_stability_prime_steps_20261211.md). In each residue root sector of order u, the residual polynomial B is the product of \(f_f=\Phi_{p^f}\) for \(f\in K\), after dividing the coordinate by its residue lift and ignoring units. Since the coordinate satisfies \(x^{p^h}=1\) modulo B, A acts as \(p^a\) times a unit; this gives rab. For \(e\ne f\) the determinant of \(f_e\) on the \(f_f\)-factor has valuation \(\varphi(p^{\min(e,f)})\): if e>f, evaluation gives p at every primitive \(p^f\)-root; the other order follows by resultant symmetry. Determinants multiply even when the lower factors do not split integrally. There are \(\varphi(u)\) sectors, so the result follows without pretending to read separate Smith factors from those determinants.

If the clock increases from h to h+1 with u fixed, there are two exact possibilities, before multiplying by \(\varphi(u)\):
- A chosen next stage decreases the valuation by b. The high-factor term loses rb and the new interaction adds (r−1)b.
- A missing next stage increases it by \(ra\varphi(p^{h+1})+(r-1)\sum_{e\in J}\varphi(p^e)\).

These changes concern a fixed sector; adding a prime also activates new prime-to-p sectors at other primes, so a local decrease need not help the total integral optimum.

## No torsion-free repeat of a nontrivial Gaussian block

For r≥2, a sector contributes zero iff its selected chain is empty or *every* lower stage 0,…,h is selected. A high stage with any missing lower one makes rab positive; a low selected stage with a missing lower stage makes the resultant term positive. Conversely without missing lower stages there is no residual lattice.

For an interior Gaussian binomial \({a\brack b}_q\) with \(0<b<a\), \(\Phi_1\) is absent, but the value at q=1 is \(\binom ab>1\). For each prime p dividing this binomial, \(\Phi_{p^e}\) occurs for a positive number of e (its value there is p; non-prime-power cyclotomic factors have value 1). The u=1 sector is present in every palette and always misses stage 0. Thus **no palette eliminates torsion when r≥2**. The quantitative lower bound is \(\binom ab^{\,r-1}\), since each selected p-power contributes at least r−1 units to the valuation through the missing stage zero, whether the selected stage is below or above the clock. For \(P=[t]_q\) the bound is sharp at \(m=t\).

## Finite optimum, and a different optimum after repetition

There is always an optimal m dividing \(L=\mathrm{lcm}(S)\): replacing m by gcd(m,L) cannot increase any primary valuation. For a fixed p, this deletes some residue sectors, all with nonnegative contributions. If it also lowers h, only levels above the largest selected p-adic level of the whole support are removed. These are missing stages and their removal cannot increase any retained sector by the clock-step formula. This gives an exact finite search for the minimum order and does not require individual Smith exponents.

For distinct prime conductors S and r≥2 the unique smallest optimum among divisors of L is the palette equal to the largest prime in S. Indeed choosing no prime gives \(\prod p^r\); choosing just p divides this by p. Choosing a subset containing at least two primes gives, for each chosen p, \(r-1+(r-1)\sum_{q\ne p,\ q\text{ chosen}}(q-1)\ge r\), because missing mixed conductor pq meets the selected conductor q. Unchosen primes still pay at least r. 

For \(P={7\brack3}_q=\Phi_5\Phi_6\Phi_7\), the same lower bound from conductors 5 and 7 still holds at those primes: the extra conductor 6 is in a distinct prime-to-p sector for p=5 and p=7 and adds only nonnegative costs. Palette 7 attains this bound, since conductor 6 has no residual contact for period 7 at any prime. The optimum order is therefore \(5^r7^{r-1}\), already attained at period **7** for every r≥2. In contrast the unpowered least clean period was **35**, and the permanently clean period **210**. The three targets really differ.

## Replay

Generate the actual Gaussian polynomials on cyclic group algebras by the q-Pascal recurrence, convolve to powers two and three, and compare free rank and total torsion valuation with modular elimination. The 7,280 cases cover a≤14, palettes through ten, and the first four primes.

~~~js
function hist(A,p,h){
 A=A.map(r=>r.slice());let n=A.length,q=p**h,at=0,H=[];
 for(let e=0;e<h;e++){
  let start=at;
  while(at<n){
   let i=at,j=at,found=false;
   for(i=at;i<n&&!found;i++)for(j=at;j<n;j++)if(A[i][j]%p){found=true;break}
   if(!found)break;i--;[A[i],A[at]]=[A[at],A[i]];
   if(j!==at)for(let a=at;a<n;a++)[A[a][j],A[a][at]]=[A[a][at],A[a][j]];
   let u=A[at][at],v=q,x=1,y=0;while(v){let d=Math.floor(u/v);[u,v]=[v,u-d*v];[x,y]=[y,x-d*y]}let inv=(x%q+q)%q;
   for(let a=at+1;a<n;a++)if(A[a][at]){
    let c=A[a][at]*inv%q;
    for(let b=at+1;b<n;b++)A[a][b]=(A[a][b]-c*A[at][b]+q*q)%q;
    A[a][at]=0;
   }at++;
  }
  H.push(at-start);q/=p;
  for(let a=at;a<n;a++)for(let b=at;b<n;b++)A[a][b]/=p;
 }return H.join()
}

const divisors=n=>Array.from({length:n},(_,i)=>i+1).filter(d=>n%d===0);
const phi=n=>Array.from({length:n},(_,i)=>i).filter(i=>gcd(i,n)===1).length;
const gcd=(a,b)=>b?gcd(b,a%b):a;
function carry(a,b){return new Set(Array.from({length:a},(_,i)=>i+1).filter(d=>Math.floor(a/d)>Math.floor(b/d)+Math.floor((a-b)/d)))}
function predict(S,m,p,h){
 let l=m,H=0;while(l%p===0){l/=p;H++}
 let out=Array(h).fill(0);
 for(let u of divisors(l)){
   let a=0,rank=0;
   for(let d of S)if(d%u===0){let z=d/u,e=0;while(z%p===0){z/=p;e++}if(z===1&&e>H)a++}
   for(let e=0;e<=H;e++)if(!S.has(u*p**e))rank+=phi(u*p**e);
   if(a<h)out[a]+=rank;
 }return out.join();
}
function rows(a,b,m,q){
 let P=Array.from({length:b+1},()=>Array(m).fill(0));P[0][0]=1;
 for(let n=1;n<=a;n++) for(let j=Math.min(n,b);j>=1;j--)
 for(let x=0;x<m;x++)P[j][(x+n-j)%m]=(P[j][(x+n-j)%m]+P[j-1][x])%q;
 return Array.from({length:m},(_,i)=>Int32Array.from({length:m},(_,j)=>P[b][(m+i-j)%m]));
}

function cost(S,m,p,r){
 let w=m,h=0;while(w%p===0){w/=p;h++}
 let z=0;
 for(let u of divisors(w)){
   let selected=[],missing=[],a=0;
   for(let e=0;e<=h;e++)(S.has(u*p**e)?selected:missing).push(e);
   for(let d of S)if(d%u===0){let x=d/u,e=0;while(x%p===0){x/=p;e++}if(x===1&&e>h)a++}
   let b=missing.reduce((s,f)=>s+phi(p**f),0);
   let c=selected.reduce((s,e)=>s+missing.reduce((t,f)=>t+phi(p**Math.min(e,f)),0),0);
   z+=phi(u)*(r*a*b+(r-1)*c);
 }return z
}
let checks=0;
for(let a=2;a<=14;a++)for(let b=1;b<a;b++)for(let m=1;m<=10;m++)for(let [p,h] of [[2,10],[3,8],[5,7],[7,6]])for(let r of [2,3]){
 let S=carry(a,b),q=p**h,D=rows(a,b,m,q)[0],V=Array.from({length:m},(_,i)=>+(i===0));
 for(let j=0;j<r;j++){let W=Array(m).fill(0);for(let x=0;x<m;x++)for(let y=0;y<m;y++)W[(x+y)%m]=(W[(x+y)%m]+V[x]*D[y])%q;V=W}
 let M=Array.from({length:m},(_,i)=>Int32Array.from({length:m},(_,j)=>V[(m+j-i)%m]));
 let out=hist(M,p,h).split(",").map(Number),free=[...S].filter(d=>m%d===0).reduce((z,d)=>z+phi(d),0);
 if(out.reduce((x,y)=>x+y,0)!==m-free||out.reduce((x,y,i)=>x+y*i,0)!==cost(S,m,p,r))throw Error([a,b,m,p,r,out,free,cost(S,m,p,r)]);
 checks++;
}
console.log({checks});
~~~
