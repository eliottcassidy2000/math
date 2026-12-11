# The odd-characteristic Singer polar insertion has an exact cyclic cost

**PROVED, one explicit insertion per classical cyclic Singer chart.** This is the separable analogue of the [exceptional binary Singer insertion](gauss_singer_cyclic_inseparable_unique_worst_insertion_20261211.md). It is not a claim about the worst odd-characteristic insertion or integer unwrapping, and does not resolve [Erdős #44](https://conjectures.io/problems/erdos44-erdos-44).

Let \(f(T)=T^3+aT^2+bT+c\) be irreducible over \(\mathbb F_q\), with \(q\) odd and characteristic not 3. Write the old Singer points as \([\theta-t]\) and \([1]\), where \(f(\theta)=0\), \(t\in\mathbb F_q\), and brackets denote projective classes. Insert \(x=[f'(\theta)/3]\), which is outside the old line since \(f'/3\) is monic quadratic. Define
\[
 \epsilon=\mathbf{1}_{q\equiv1\bmod3},\qquad
 n=\begin{cases}q-1&\epsilon=1,\\q+1&\epsilon=0,\end{cases}
 \qquad n=2^v m,\quad m\text{ odd}.
\]
Let \(O_m\) be the number of odd cycles in the permutation \(u\mapsto 1-2u\bmod m\). The exact number of old points that must be deleted to insert \(x\) and remain cyclic Sidon is
\[
 \boxed{\
 \epsilon+
 \begin{cases}
 (n-m)/3,&v\text{ even},\\[2pt]
 (2n-m+3O_m)/6,&v\text{ odd}.
 \end{cases}}
\]
For example it is 3 at \(q=7\), 8 at \(q=23\), 19 at \(q=67\), 64 at \(q=193\), and 68 at \(q=257\). A divisor formula for \(O_m\) is given below.

## The polar map and its critical pair

For an outside insertion \([\delta(\theta)]\) with \(\delta\) monic quadratic, the collision center of the old point indexed by \(t\) is \(F_\delta(t)=t-f(t)/\delta(t)\), interpreted on the projective line. Indeed a collision with the center indexed by \(r\) makes the degree-at-most-two remainder of \(\delta(T)(T-r)\) modulo \(f\) proportional to a product of two old linear factors, one vanishing at \(T=t\). Evaluating the remainder gives \(\delta(t)(t-r)-f(t)=0\); the same argument with binary forms includes poles and infinity. Conversely the other factor then has a rational root or is the infinity factor. The nodes of the cyclic collision graph are the image of \(F_\delta\); its edges join a center to the center in which it serves as an endpoint. This is precisely the graph of \(F_\delta\) on its image, with collision edges identified as undirected edges for matching.

Take \(\delta=f'/3\) and homogenize \(f\) as a binary cubic \(\widetilde f\). The map is \([-\widetilde f_Y:\widetilde f_X]\), so it is equivariant under projective changes of variables (the gradient transforms contragrediently and the alternating two-by-two matrix converts this into conjugation). Put the three distinct fixed roots at the cube roots of unity over the algebraic closure. The map becomes \(z\mapsto z^{-2}\) there, with its two critical points exchanged. Conversely a separable quadratic with its two critical points forming a 2-cycle becomes \(z\mapsto K/z^2\) by placing the critical points at 0 and infinity, then becomes inverse squaring by rescaling. The automorphisms of inverse squaring act as all six permutations on the three fixed roots (multiply by a cube root and invert). Thus for a given irreducible fixed-root triple there is exactly one such map, namely the polar map. In odd characteristic 3 there is no such insertion: inverse squaring has a single geometric fixed point of multiplicity three there.

The homogeneous critical form in the original coordinate has coefficients
\[
       (a^2-3b)T^2+(ab-9c)T+(b^2-3ac).
\]
Indeed \(3ff''-2(f')^2\) is minus twice this form in the derivative numerator. Its discriminant is \(-3\operatorname{disc}(f)\). The discriminant of an irreducible cubic over an odd finite field is a nonzero square (Frobenius acts as an even permutation). Hence the critical pair is rational if \(q\equiv1\bmod3\), and conjugate quadratic otherwise.

The same critical form, without the scalar \(-2\), is \(f'^2\bmod f\). Therefore the doubled-insertion equation \(2x=c_1+c_2\) in cyclic logs exists exactly in the split case and its old points are the two critical points (allowing infinity). Each is the unique, doubled preimage of the other under the polar map. Both corresponding collision constraints already require a deletion from this same pair. The exact count below thus has no extra doubled-sum cost.

## Cyclic clock and exact matching

In the split case the rational critical 2-cycle contributes one deletion. The remaining points are a cyclic torus of order \(q-1\), with map \(z\mapsto K/z^2\). In the nonsplit case the rational points are the norm-one torus of order \(q+1\) in the coordinate putting the conjugate critical points at 0 and infinity; its map is again \(z\mapsto K/z^2\). The torus claim follows directly from choosing the coordinate as a ratio of the two conjugate linear factors, for which every rational point satisfies \(z^q=z^{-1}\). Thus on the exponent group of order \(n\) the map is \(j\mapsto K_0-2j\). There is no rational fixed point, so \(3\mid n\) and \(3\nmid K_0\).

On the \(2^v\)-component translate by its unique fixed residue (three is invertible there); the map then acts as multiplication by \(-2\). Its image has size \(2^{v-1}\) on this component. On the odd component the map is a permutation conjugate to \(u\mapsto1-2u\bmod m\): translation changes the constant by a multiple of 3, and inversion exchanges the two nonzero residue classes modulo 3. Thus the image graph on the torus consists of the odd-component cycles, with one full binary tree hung off each cycle vertex if \(h=v-1>0\): the unique initial nonzero child has 2-adic coordinate \(2^{h-1}\) after dividing the even image by 2, and each nonleaf child has two preimages until depth \(h\). When \(h=0\) there are just the cycles.

A full binary tree of height \(h-1\) has matching size \(\lfloor 2^h/3\rfloor\), and its root is available at no cost for a bridge to the cycle exactly when \(h\) is odd. This follows by the elementary tree recursion: an available child gives gain one at its parent, while if all children already gain one below, matching the parent to one of them brings no improvement. These gains alternate on a full binary tree. For odd \(h\) use all \(m\) bridges. For even \(h\), including \(h=0\) with no trees, retain the cycle matching, of size \((m-O_m)/2\). This is optimal: when a bridge fails to increase the local matching size it can only remove cycle options; when every bridge increases it by one it dominates using a cycle edge instead. Subtract the matching size from the \(n/2\) collision nodes on the torus (the [one-point matching formula](erdos44_four_mark_total_classical_obstruction_and_cyclic_patch_erdos_20261211.md)), and include the split critical contribution to obtain the boxed formula.

For the promised expression, conjugate the odd affine permutation to multiplication by \(-2\) on the slice \(y=3u-1\bmod 3m\). It is exactly the slice \(y\equiv-1\bmod3\). On the stratum \(d=3m/\gcd(y,3m)\) the orbit length is \(\operatorname{ord}_d(-2)\). Only divisors \(d\mid3m\) with \(v_3(d)=v_3(m)+1\) occur; for each such \(d\), half of the \(\varphi(d)\) reduced residues satisfy the required mod-3 class, by negation. Hence
\[
 O_m=\sum_{\substack{d\mid3m,\ v_3(d)=v_3(m)+1\\
                     \operatorname{ord}_d(-2)\ \mathrm{odd}}}
             \frac{\varphi(d)}{2\operatorname{ord}_d(-2)}.
\]

## Exact replay

The replay below compares the formula against a generic leaf-peeling and cycle-matching computation on the projective rational map. It checks all 5,232 irreducible monic cubics at primes \(5,7,11,13,17,19\) and 20 further prime-field representatives, through 257. The Hessian roots and their swap are checked directly. No part of the proof needs these finite checks.

~~~js
const ps=[5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,127,193,257];
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
let cases=0,maxDepth=0;const selected=[];
for (const q of ps) {
 const mod=(x,n=q)=>(x%n+n)%n, inf=q, inv=Array(q).fill(0);
 for(let t=1;t<q;t++)for(let u=1;u<q;u++)if(mod(t*u)===1){inv[t]=u;break;}
 const split=q%3===1, n=split?q-1:q+1;let m=n,v=0;
 while(m%2===0){m/=2;v++;}
 maxDepth=Math.max(maxDepth,v);let O=0;
 for(let d=1;d<=3*m;d++)if((3*m)%d===0&&((3*m/d)%3)!==0){
    let h=1,x=mod(-2,d);while(x!==1){x=mod(-2*x,d);h++;}
    let phi=0;for(let y=1;y<=d;y++)if(gcd(y,d)===1)phi++;
    if(h%2)O+=phi/(2*h);
 }
 const pred=(v%2?(2*n-m+3*O)/6:(n-m)/3)+Number(split);
 loop: for(let a=0;a<q;a++)for(let b=0;b<q;b++)for(let c=1;c<q;c++){
    const f=x=>mod(((x+a)*x+b)*x+c);
    if(Array.from({length:q},(_,x)=>x).some(x=>f(x)===0))continue;
    const F=Array.from({length:q+1},(_,x)=>{if(x===inf)return mod(-a*inv[3]);
         const d=mod((3*x+2*a)*x+b);return d===0?inf:mod(x-3*f(x)*inv[d]);});
    const A=mod(a*a-3*b),B=mod(a*b-9*c),C=mod(b*b-3*a*c);
    const R=Array.from({length:q+1},(_,x)=>x).filter(x=>x===inf?A===0:mod(A*x*x+B*x+C)===0);
    if(R.length!==(split?2:0)||(split&&(F[R[0]]!==R[1]||F[R[1]]!==R[0])))throw Error("Hessian");
    const S=[...new Set(F)],N=Array(q+1).fill(0),gain=Array(q+1).fill(0),sum=Array(q+1).fill(0);
    for(const x of S)N[F[x]]++;
    const queue=S.filter(x=>!N[x]),dead=new Set;
    for(let i=0;i<queue.length;i++){
      const x=queue[i], y=F[x];dead.add(x);sum[y]+=sum[x]+gain[x];if(!gain[x])gain[y]=1;
      if(!--N[y])queue.push(y);
    }
    let best=0;
    for(const x of S)if(!dead.has(x)){
      const cyc=[];let y=x;do{cyc.push(y);dead.add(y);y=F[y];}while(y!==x);
      const m0=cyc.length;best+=cyc.reduce((z,y)=>z+sum[y]+gain[y],0);
      function path(l,r){let a=0,b=0;for(let i=l;i<r;i++){const c=Math.max(b,a+Number(!gain[cyc[i]]&&!gain[cyc[i+1]]));a=b;b=c;}return b;}
      best+=Math.max(path(0,m0-1),!gain[cyc[0]]&&!gain[cyc[m0-1]]?1+path(1,m0-2):0);
    }
    if(S.length-best!==pred)throw Error([q,a,b,c,S.length-best,pred]);
    if(q>19){selected.push([q,v,O,pred,a,b,c]);cases++;break loop;}
    cases++;
 }
}
if(cases!==5252||maxDepth!==6)throw Error('coverage');
console.log({cases,maxDepth,selected});
~~~

**Boundary.** This classifies the unique odd-characteristic Singer insertion with a critical 2-cycle, not all odd insertions. Integer unwrapping prunes this graph and is not covered by the cyclic count.
