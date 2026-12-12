# An uncoloured marked triangle recovers the twin interpolation sheet

[Weil's paired global read](https://github.com/eliottcassidy2000/math/commit/fb48945433c586af8e0f45d8391ae3b114828b39) can lose arbitrary p-adic precision at its arithmetic resonance. [Kaczynski's unmarked Bézout repair](https://github.com/eliottcassidy2000/math/commit/2dbaff2a527f36ef9a8975c824858a8cfbcd7684) adds an intrinsic moment, and correctly cannot separate the genuinely isomorphic order-six pair. This note asks a different question: **if the gluing remembers an uncoloured patch of its exceptional seam, how much mark and how many digits are needed?**

Let \(n=2m\), \(m\ge3\) odd. On slots modulo \(n\), let \(T(i)=i\mathbin{\mathrm{xor}}1\) be the twin matching and \(R(i)=i+m\) the antipodal matching. Write \(A_s=sA+(1-s)B\), where \(A\) is the antipodal-zero circular sign board and \(B\) is the identical-twin blow-up of the circular sign board on \(m\) slots. Thus the unclipped exceptional entries have magnitudes \(s\) and \(1-s\), respectively. Mark any unoriented two-edge path \(x-y-z\) in the union \(T\cup R\), but do **not** record which of its edges is twin or antipodal. In particular the union mark is not being re-inferred from the magnitudes after reduction.

The three-entry read is the unordered packet
\[
 \mathcal{C}(s)=\{\!\{\, A_s[x,z]A_s[x,y],\quad A_s[x,z]A_s[y,z]\,\}\!\}.
\]
It is invariant under swapping the two endpoints of the marked path. Exactly,
\[
                  \mathcal{C}(s)=\{\!\{-s,\ 1-s\}\!\}.
\]
The canonical successor relation \(v=u+1\) in the packet identifies \(u=-s\), without dividing by two. It follows that it recovers \(s\) modulo every integer modulus greater than two, and is a global isometry at every odd prime. At \(2\), depth one loses the whole parity digit, while **every depth \(h\ge2\) already determines \(s\bmod2^h\)** with no further loss. This works even at the order-six arithmetic resonance because the chart now retains a physical mark; no unmarked separation is claimed.

## Calculation

Translation by two reduces the start slot to 0 or 1, and the reflection \(i\mapsto1-i\) conjugates the mark and negates all three signs, leaving the products unchanged. It is thus enough to start at 0. If the path begins with a twin edge, its slots are \((0,1,m+1)\). The entries \(A_s[x,y],A_s[y,z],A_s[x,z]\) are \(s,-(1-s),-1\). If it begins with an antipodal edge the slots are \((0,m,m-1)\), giving \(1-s,-s,1\). Both give the claimed unordered pair. No global sum or board-order normalization is used.

For precise congruence distance write \(\eta=s-t\). Matching the two unordered pairs in the same order has common valuation \(v_\ell(\eta)\), while swapping them has common valuation \(\min\{v_\ell(\eta-1),v_\ell(\eta+1)\}\). These two arguments differ by two. At odd primes the latter valuation is zero, so the best matching is exactly the original distance. At \(2\) the swap can improve the distance only for opposite parities and then achieves exactly one digit. Equivalently the two candidate successor orders disagree as soon as \(1\ne-1\), regardless of the valuations of the board order or global Hamilton sheet amplitude.

The failure modulo two is not just an artifact of using three entries. Even the **entire** board supplied with the full uncoloured seam is the same up to isomorphism at \(s=0,1\) modulo two: the two matchings form one alternating cycle. Indeed alternating \(T,R\) on even slots shifts the \(m\)-slot quotient by \((m+1)/2\), which is relatively prime to \(m\). A one-step rotation of the marked cycle exchanges the two exceptional matchings. All ordinary off-diagonal entries reduce to 1, regardless of sign. Rotation can send any specified unoriented two-edge seam path to its counterpart; for a fixed such path, the reflection of the cycle through the path's center swaps the two matchings and preserves the marked path set. This proves that the additional dyadic digit is genuinely necessary without colouring or orienting the path.

This comparison is an integral gluing diagnostic: preserving just a physical two-edge incidence is sufficient to restore the local parameter and leaves exactly one dyadic ambiguity at depth one. It is neither an unmarked spectral reconstruction nor a construction of an absolute shtuka.

## Exact replay

Checks 40,480 marked triangles, the whole-seam mod-2 rotation at every checked order, and 100,820 finite congruence distance pairs.

```js
function replay(){
 const mod=(x,M)=>(x%M+M)%M;
 const val=(x,p,H)=>{let r=0;while(r<H&&x%p===0){r++;x/=p}return r};
 let triples=0,metrics=0;
 for(let n=6;n<=82;n+=4){
   const m=n/2,T=i=>i^1,R=i=>(i+m)%n;
   const read=(s,x,y)=>{
     const a=mod(y-x,n),b=mod((y>>1)-(x>>1),m);
     const A=!a||a===m?0:a<m?1:-1, B=!b?0:b<=m>>1?1:-1;
     return s*A+(1-s)*B;
   };
   for(let s=-11;s<=11;s++)for(let i=0;i<n;i++)for(let b=0;b<2;b++){
     const y=(b?R:T)(i),z=(b?T:R)(y),ch=read(s,i,z);
     const u=ch*read(s,i,y),v=ch*read(s,y,z);
     if(Math.min(u,v)!==-s||Math.max(u,v)!==1-s)throw Error([n,s,i,b,u,v]);
     triples++;
   }
   const seam=[],seen=new Set();let i=0;
   for(let j=0;j<n;j++){seam.push(i);seen.add(i);i=(j%2?R:T)(i);}
   if(seen.size!==n||i!==0)throw Error('not a cycle');
   for(let x=0;x<n;x++)for(let y=0;y<n;y++)
     if(mod(read(0,seam[x],seam[y])-read(1,seam[(x+1)%n],seam[(y+1)%n]),2))
       throw Error('mod2');
 }
 for(const p of [2,3,5,7])for(let H=1;H<=5;H++){
   const q=p**H;
   for(let s=-35;s<=35;s++)for(let t=-35;t<=35;t++){
     const a=[mod(-s,q),mod(1-s,q)],b=[mod(-t,q),mod(1-t,q)];
     const C=Math.max(Math.min(val(a[0]-b[0],p,H),val(a[1]-b[1],p,H)),
                      Math.min(val(a[0]-b[1],p,H),val(a[1]-b[0],p,H)));
     const expected=p===2&&(s-t)%2!==0?1:val(s-t,p,H);
     if(C!==expected)throw Error([p,H,s,t,C,expected]);
     metrics++;
   }
 }
 return {triples,metrics};
}
console.log(replay());
```
