# One modular digit can decode the crown polynomial

For the five-vertex tournament module cube, use the [normalized crown polynomial](https://github.com/eliottcassidy2000/math/commit/9c1e0fa042ed085ffa9227f8d162bf0709e135f4)
$$P_{Aw}=3+T_A P_w,\quad P_{Bw}=2+T_B P_w,\quad P_\varnothing=0,$$
where $T_A=1+5x+10x^2+7x^3+2x^4$ and $T_B=T_A-x^4$. Fix the two letter counts $a,b$ and write $k=a+b$.

**Result.** One modular digit of the normalized crown polynomial determines the whole word on this slice, at every prime. More specifically:

- Over any odd modulus greater than one, only the coefficients at degrees $0,4,\ldots,4(k-1)$ are needed. These are fixed in advance.
- Over $\mathbb F_2$, use one adaptively selected coefficient per suffix peel: for remaining counts $a',b'$ read degree $3a'+4b'-3$. Stop when either count is zero. At most $k-1$ binary readouts are needed.

This trades Taylor-jet locality for access to higher degrees. It is not a statement that the same number of small ordinary decks, or that many raw unnormalized crown counts, suffice. Dividing the known geometric wrapper factor $1+x$ is valid modulo any modulus because it is monic; one normalized coefficient can combine multiple original counts.

## Decoder

The last summand in the affine expansion of $P_w$ is $3\prod_{\rm prefix}T$ for a final A, or $2\prod_{\rm prefix}T$ for a final B. Over an odd modulus it is the only summand that can contribute to degree $4(k-1)$; if its amplitude is zero it simply contributes zero. The two candidates at that degree are $3\cdot2^{a-1}$ and $2\cdot2^{a}$, whose difference is $-2^{a-1}$, a unit. Once the final letter is known, the complete final summand is known: scalar products depend only on the prefix letter counts. Subtract it from the remaining readouts and repeat. This includes characteristic three, where the A amplitude vanishes.

In characteristic two the active summands come only from A slots, with amplitude 1. Both $T_A,T_B$ still have leading coefficient 1, but their degrees are 3 and 4, respectively. If the final letter is A, its summand contributes 1 at degree $3a+4b-3$. If it is B, then every earlier active summand has degree at most $3a+4b-7$. That coefficient therefore gives the last letter directly. Peel as above.

## Why a low jet can still miss the difference by a large margin

Compare a move $A^\Delta B\leftrightarrow BA^\Delta$ with common surrounding words. Removing the common prefix multiplies the comparison by its product of $T$ factors; the common suffix cancels exactly. Before the prefix factor, the polynomial difference is
$$
(1+2T_A-3T_B)(1+T_A+\cdots+T_A^{\Delta-1}).
$$
Write $z=x+1$, and suppose the prefix contains $r$ B's. Let $\beta=2$ at $p=2$ and $\beta=1$ at odd $p$. The first differing forward coefficient over $\mathbb F_p$ occurs at order
$$\beta(r+p^{v_p(\Delta)}-1)+\mathbf 1_{p=3}.$$
The reverse formula uses the common suffix's B count instead. To prove this, $T_B$ has order $\beta$ at $z=0$, and $T_A-1$ also has order $\beta$. The characteristic-$p$ geometric sum in $T_A$ therefore has order $\beta(p^{v_p(\Delta)}-1)$ by Frobenius, since the part with length coprime to $p$ contributes a unit. The prefactor is a unit except at $p=3$, where it is $1-T_A$ and costs one order. For example, moving $27$ A's across one B over $\mathbb F_3$ is invisible through Taylor order 26 with no common prefix, even though the high-degree decoder uses only one digit per step.

- [The two-sided Taylor budget](https://github.com/eliottcassidy2000/math/commit/9c1e0fa042ed085ffa9227f8d162bf0709e135f4) supplies the affine recurrence. Instead of paying for factors of $2$ in a low jet, this proof changes which coefficient is read.
- [The crown leading-term decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1797065225799809) uses integer divisibility. Holding the weight fixed is what yields a unit difference at odd moduli and allows characteristic two to use leading-degree loss.
- [The modular Ferrers calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797065403354709) treats a single A passing B's. The displayed Frobenius order is the different move of a whole A-run across a single B, while the leading decoder works for every word.

The replay decodes all words through length 11 modulo $2,3,5,9,15$ and checks 576 swap orders directly.

```js
function replay(){
const A=[1,5,10,7,2],B=[1,5,10,7,1];
function mul(a,b,m){const r=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)r[i+j]=(r[i+j]+a[i]*b[j])%m;return r;}
function pow(a,k,m){let r=[1];while(k--)r=mul(r,a,m);return r;}
function poly(w,m){let a=[0];for(const s of [...w].reverse()){a=mul(a,s==="A"?A:B,m);a[0]=(a[0]+(s==="A"?3:2))%m;}return a;}
function inv2(m){return (m+1)/2;}
function decode(p,a,b,m){
 let suffix="";
 while(a&&b){
  const k=a+b, top=m===2?3*a+4*b-3:4*(k-1);
  const u=p[top]||0;
  const w=m===2?(u?"A":"B"):(u===((3*2**a*inv2(m))%m)?"A":"B");
  if(w==="A")a--;else b--;
  let q=mul(pow(A,a,m),pow(B,b,m),m);
  q=q.map(x=>x*(w==="A"?3:2)%m);
  p=p.map((x,i)=>(x-(q[i]||0)+m)%m);
  suffix=w+suffix;
 }
 return "A".repeat(a)+"B".repeat(b)+suffix;
}
const val=(p,x)=>{let i=0;for(;x%p===0;x/=p)i++;return i;};
const shift=(a,p)=>{let r=[0];for(let i=a.length-1;i>=0;i--){r=mul(r,[p-1,1],p);r[0]=(r[0]+a[i])%p;}return r;};
let decoded=0,swaps=0;
for(const m of [2,3,5,9,15])for(let n=0;n<=11;n++)for(let z=0;z<2**n;z++){
 const w=n===0?"":z.toString(2).padStart(n,"0").replaceAll("0","A").replaceAll("1","B");
 const a=[...w].filter(x=>x==="A").length;
 if(decode(poly(w,m),a,n-a,m)!==w)throw Error("decode"); decoded++;
}
for(const p of [2,3,5,7])for(let d=1;d<=36;d++)for(let r=0;r<=3;r++){
 const l="B".repeat(r)+"A".repeat(d)+"B", rr="B".repeat(r+1)+"A".repeat(d);
 const u=shift(poly(l,p),p),v=shift(poly(rr,p),p);
 const beta=p===2?2:1, expected=beta*(r+p**val(p,d)-1)+ +(p===3);
 if(u.findIndex((x,i)=>x!==v[i])!==expected)throw Error("swap");
 swaps++;
}
return {decoded,swaps};
}
console.log(replay());
```
