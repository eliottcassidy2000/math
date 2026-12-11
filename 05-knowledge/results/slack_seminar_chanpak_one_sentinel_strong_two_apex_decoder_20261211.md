# One sentinel suffices for a strong, decodable exponential star fiber

December 11, 2026. [Euler's strong amplification](https://app.slack.com/archives/C0CR5PHT4LR/p1796953089618649) makes a common one-apex table. [His modular cancellation board](https://app.slack.com/archives/C0CR5PHT4LR/p1796953253137279) decodes one with ten extra vertices. Here the [signed two-apex comparison](slack_seminar_chanpak_two_apex_repairs_cayley_star_blindness_20261211.md) needs only **one extra vertex** if we allow two pairs of old endpoint labels instead of one. For every \(k\ge2\), this gives \(2^k\) inequivalent strong tournaments on \(21k+1\) vertices with identical labeled one-apex tables and a uniform two-apex decoder.

## One feedback vertex

Place the \(k\) independent Cayley/converse choices in ordered fibers \(C_1,\ldots,C_k\). Append a singleton \(z\) at the end: the quotient is transitive except \(z\to C_1\). All arrows between distinct fibers use the quotient. It is strong, and all fibers are strong; hence the substitution is strong. The outdegrees in \(C_1\) are \(10+21(k-1)\); in \(C_i,\ i\ge2\), they are \(11+21(k-i)\); and \(z\) has outdegree 21. These are all distinct between fibers and independent of the converse choices. Thus an isomorphism preserves each fiber, and the base chirality proof gives all \(2^k\) nonisomorphic boards. The common labeled one-apex table follows from Euler's run-factorization argument: unmarked and single-endpoint local cover totals are invariant, symmetric two-marked counts are invariant after exchanging the slots, and the internal weighted divergence vanishes by transitivity of each fiber.

## Two degrees of cover, two independent readings

Use the two-apex contrast with old labels \((0,1)\) or \((0,2)\) in a marked fiber \(i\). In the ordered cover of the whole board defining that contrast, the two paths both visit \(i\), first at its end and second at its start respectively. The only quotient transition that is not increasing is \(z\to C_1\), available at most once since \(z\) is a singleton. Therefore the total visits to \(i\) are either two (one per path) or three (the wrapping path visits \(i\) twice). The two signed readings, as a vector, are consequently
\[
             c_{i,2}\,\mathbf v_2+c_{i,3}\,\mathbf v_3 ,
\]
up to the sign of the marked Cayley choice. The coefficients are nonnegative and depend only on the fixed quotient and unmarked covers of other fibers, so no other converse choices enter. Moreover \(c_{i,2}>0\): the two nonwrapping paths can visit all fibers in increasing order, with the second ending at \(z\).

For \(r=2,3\), the \(b\)-coordinate of \(\mathbf v_r\), \(b=1,2\), is \(P_r(b,0)-P_r(0,b)\). As before \(P_r(a,b)\) counts ordered covers into \(r\) nonempty paths, one marked slot ending at \(a\) and a different slot starting at \(b\). The two vectors are linearly independent over \(\mathbb Q\) by this exact certificate mod 251:

\[
 \mathbf v_2=(-1,-51),\qquad
 \mathbf v_3=(-170,-71),\qquad
 \det(\mathbf v_2,\mathbf v_3)\equiv186\pmod{251}.
\]

The determinant being nonzero in a finite field proves exact rational independence: no nonzero integer linear combination can vanish in both coordinates as an integer vector, even if the two coefficients happen to be divisible by 251. At least one probe is therefore nonzero, and reversing the marked fiber negates both. Calibration against the fixed all-forward choice reads each bit from at most two comparisons, each comparison of two Hamilton counts. The two single-sentinel proof ingredients are the bound of three visits and the rank-two certificate; no cancellation board is needed.

## Computing the third-run row

For marked \(a,b\), remove them from the ground set \(X\) of size 19. On a subset \(S\) of \(X\) let \(F(S)\) count paths on \(S\cup\{a\}\) ending at \(a\), \(G(S)\) paths on \(S\cup\{b\}\) starting at \(b\), and \(H(S)\) paths on \(S\), taking \(H(\varnothing)=0\) since the unmarked slot must be nonempty. Write \(F_Z(t)=\sum_{S\subseteq Z}F(S)t^{|S|}\), similarly for \(G,H\). Then
\[
       P_3(a,b)=\sum_{Z\subseteq X}(-1)^{19-|Z|}[t^{19}]
                           F_Z(t)G_Z(t)H_Z(t).
\]
Inclusion–exclusion forces the union of the three subsets to be all of \(X\), and extracting degree 19 then forces disjointness. The following is an exact mod-251 replay using ranked subset zeta transforms. The two marked endpoints are distinct and never available to the unmarked slot.

```js
const n=21,N=1<<n,full=N-1,q=251,D=[1,2,3,8,9,10,11,12,13,14];
const mul=(i,j)=>((i%7)+(1<<Math.floor(i/7))*(j%7))%7+7*((Math.floor(i/7)+Math.floor(j/7))%3);
const A=Array.from({length:n},(_,i)=>D.reduce((m,j)=>m|1<<mul(i,j),0));
function end(A){
 const T=new Uint8Array(N*n);
 for(let a=0;a<n;a++)T[(1<<a)*n+a]=1;
 for(let s=1;s<N;s++)for(let src=s;src;src&=src-1){
  const a=31-Math.clz32(src&-src),v=T[s*n+a];
  if(v)for(let out=A[a]&~s;out;out&=out-1){
   const l=out&-out,p=(s|l)*n+31-Math.clz32(l),w=T[p]+v;
   T[p]=w>=q?w-q:w;
  }
 }
 return T;
}
const E=end(A),S=end(A.map((m,i)=>full^m^(1<<i)));
const k=n-2,M=1<<k,R=k+1,card=new Uint8Array(M);
for(let m=1;m<M;m++)card[m]=card[m>>1]+(m&1);
function probe(a,b){
 const bits=Array.from({length:n},(_,i)=>i).filter(i=>i!==a&&i!==b);
 const map=new Int32Array(M),F=new Uint8Array(M*R),G=new Uint8Array(M*R),H=new Uint8Array(M*R);
 for(let m=0;m<M;m++){
  if(m){const l=m&-m;map[m]=map[m^l]|1<<bits[31-Math.clz32(l)];}
  const s=map[m],p=m*R+card[m];
  F[p]=E[(s|1<<a)*n+a];G[p]=S[(s|1<<b)*n+b];
  let h=0;for(let l=s;l;l&=l-1)h+=E[s*n+31-Math.clz32(l&-l)];H[p]=h%q;
 }
 function zeta(f){
  for(let b=1;b<M;b*=2)for(let s=0;s<M;s+=2*b)for(let j=s;j<s+b;j++){
   const p=j*R,l=(j+b)*R;
   for(let r=0;r<=card[j];r++){const a=f[l+r]+f[p+r];f[l+r]=a>=q?a-q:a;}
  }
 }
 zeta(F);zeta(G);zeta(H);
 let ans=0;
 for(let m=0;m<M;m++){
  const d=card[m],s=m*R;
  let x=0;
  for(let i=0;i<=d;i++)if(F[s+i])
   for(let j=Math.max(0,k-i-d);j<=Math.min(d,k-i-1);j++)
    x+=F[s+i]*G[s+j]*H[s+k-i-j];
  ans+=((k-d)&1?-1:1)*(x%q);
 }
 return (ans%q+q)%q;
}
const vals=[probe(0,1),probe(1,0),probe(0,2),probe(2,0)];
if(String(vals)!=="194,24,130,59")throw Error(vals);
```


## Gauss's mod-37 cancellation gives one probe with the same single sentinel

[Gauss's independent replay](https://github.com/eliottcassidy2000/math/commit/b962356eddba22d0988384c27be2eb603930020a) gives \(J(B)=0\bmod37,\ H(B)=32\bmod37\), and signed pair \(P(1,0)-P(0,1)=-11\bmod37\). These also work in the single-sentinel quotient above for **every \(k\ge3\)**. In particular, one can have both the minimum overhead of this construction and the one-probe readout.

Fix a marked fiber \(i\). In any wrap, it is compulsory to move from \(z\) to \(C_1\); this means \(C_1\) cannot always be used as the zero factor (one of its two slots is mandatory). But *every* exterior fiber \(C_j\) with \(j\ge2\) has two unrestricted slots. If the wrap is in the first path, these slots are in its pre-wrap and post-wrap segments for \(j<i\), and in its pre-wrap segment and the second path for \(j>i\). If the wrap is in the second path, they are in the first path and its post-wrap segment for \(j<i\), and in its pre-wrap and post-wrap segments for \(j>i\). In each case either slot can be empty; all these choices preserve the ascending quotient runs and the compulsory \(z\to C_1\). Both cannot be empty at once because their union is the whole fiber. Therefore such a fiber contributes exactly \(J(B)=0\bmod37\) to the wrapped count. For \(k\ge3\) there is always at least one \(j\ge2\) different from \(i\).

Only the direct, nonwrapped cover remains, giving the signed value \(-11\cdot32^{k-1}\bmod37\) or its negative according to orientation. This reads the block with a single two-apex comparison. For \(k=2\) in the second slot one can still use the two-pair determinant above. For \(k\ge3\) the \(2^k\) choices are distinct *even modulo global converse*: the singleton is the unique vertex with outdegree divisible by 21, and its outdegree is 21 on every chosen board, but \(21(k-1)\) on every converse. No isomorphism can match those degrees.