# The second binary carry separates four transverse degrees

Put $q=2^d$, $d\ge2$. Read a polynomial $P(Z,W)$ at $(Z,W)=(X^q,(1+X)^q)$. Write $T=W-1-Z$ and $K=T^2-4Z$. Then $K$ reads with coefficientwise 2-adic valuation **exactly 4**, not merely at least 3. Every transverse cubic has a unique form

$$P=A(Z)+B(Z)T+C(Z)K+D(Z)TK.$$

Its read has exact valuation

$$\min\{v_2(A),\ 1+v_2(B),\ 4+v_2(C),\ 5+v_2(D)\},$$

where the valuation of a coefficient polynomial is the minimum of the valuations of its coefficients, and $v_2(0)=\infty$. For arbitrary transverse degree, take the monic remainder modulo $K^2$ first: the same rule, truncated at 8, gives the exact answer through modulus 256. This is a statement about the marked linear Pascal register, not legal integer folds or actual prime gaps.

## Proof

Write $u=X^{q/4}$, so the coarse variable is $Z=u^4$. Modulo 8 the read of $T$ is $6u^2+4(u+u^3)$. For $q=4$ this is the binomial expansion; squaring the expansion for $(1+X)^q$ gives the same formula at $2q$. Indeed, the new center is $2+6^2=38\equiv6$ and the new quarters have coefficient $2\cdot6\equiv4$, with the other terms vanishing modulo 8.

The read of $T$ is even, so its residue modulo 8 determines its square modulo 32. Subtract $4u^4$ after squaring. The terms at $u^4$ have combined coefficient $6^2-4+32=64$. The other terms at $u^2,u^3,u^5,u^6$ have coefficients $16,48,48,16$. Thus

$$K(X^q,(1+X)^q)/16\bmod2=H(u)=u^2+u^3+u^5+u^6.$$

The normalized leading reads of the four terms are $1,u^2,H,u^2H$. Over $\mathbb F_2(u^4)$ the first two span $\mathbb F_2(u^2)$, and $H$ is not in that subfield: its odd part is $u^3(1+u^2)\ne0$. Hence all four are independent. Divide any putative cancellation by the smallest valuation in the display and reduce modulo 2. The surviving nonzero coefficients multiply an independent subset, so cancellation is impossible. Uniqueness is monic division by $T^2-4Z$, and the read of $K^2$ is divisible by 256.

The boundary $q=2$ is different: $T$ reads as exactly $2X$, so $K$ reads as zero identically. For $q\ge4$, the next collision occurs at weight 8. In fact $H^2=Z+Z^3+(Z+Z^2)u^2$. Consequently $K^2-256(Z+Z^3)-128(Z+Z^2)T$ reads as zero modulo 512 despite all three terms having weight 8. This gives a specific cutoff for the four-component test.

## Connections and replay

- [Nemenyi’s mod-four budgets](https://github.com/eliottcassidy2000/math/commit/7887d4fb2fa156a8621d370bcbb7789d4d0db43f) are the first-carry experiment that prompts the question: do new residue classes appear after that carry is canceled?
- [The first-alias theorem](https://github.com/eliottcassidy2000/math/blob/b01bb3481ec7b9a5a0f602230f382d3be260a881/05-knowledge/results/heraclitus_dilated_pascal_transverse_jet_first_alias_20261212.md) isolates the first overlapping Taylor levels. Here the compensated square is retained as a generator, rather than dropped once its first residue cancels.
- [The block resolvent’s integer-basis change](https://github.com/eliottcassidy2000/math/commit/2ecf64008a2a94ecfdfb3144f68ef8153cae8d26) motivated using a single monic integral basis for every precision, rather than rebuilding the residue test modulo each power of two.

The replay checks 24,576 mixed coefficient patterns, including ties across the four valuation offsets. The proof does not depend on the finite replay.

```js
function replay() {
const M=256, add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>((a[i]||0)+(b[i]||0))%M);
const mul=(a,b)=>{const c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)if(a[i])for(let j=0;j<b.length;j++)c[i+j]=(c[i+j]+a[i]*b[j])%M;return c};
const mono=(j,c=1)=>Array(j).fill(0).concat(c);
const nu=a=>{let d=0;while(d<8&&a.every(x=>x%(2**(d+1))===0))d++;return d};
let cases=0;
for(const q of [2,4,8,16,32,64,128]){
 let t=[1];for(let i=0;i<q;i++)t=mul(t,[1,1]);t=add(add(t,[255]),mono(q,255));
 const k=add(mul(t,t),mono(q,252));
 if(q===2){if(nu(k)!==8)throw Error("q=2");continue}
 let corrected=k.slice();
 for(const j of [q/2,3*q/4,5*q/4,3*q/2])corrected=add(corrected,mono(j,240));
 if(nu(k)!==4||nu(corrected)<5)throw Error("wrong new residue");
 const basis=[[1],t,k,mul(t,k)],w=[0,1,4,5];
 for(let mask=0;mask<4096;mask++){
  let out=new Uint16Array(11*q+1),best=8;
  for(let j=0;j<4;j++){
   const u=(mask>>(3*j))&7;if(!u)continue;
   const c=2**(u-1),s=((mask>>(j+1))&3)*q,r=(4+j)*q;
   for(let i=0;i<basis[j].length;i++){
    out[s+i]=(out[s+i]+c*basis[j][i])%M;
    out[r+i]=(out[r+i]+3*c*basis[j][i])%M;
   }
   best=Math.min(best,u-1+w[j]);
  }
  if(nu(out)!==best)throw Error("valuation");
  cases++;
 }
}
return cases;
}
console.log(replay());
```
