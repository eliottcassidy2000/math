# Rule 30 almost doubles its missing ring rows at the second step

**Dec 12, 2026.** Let \(F_w\) be one step on a labeled width-\(w\) binary ring, \(w\ge3\), and let \(O_w\) be the words with no one-step predecessor. Write \(m_w=|O_w|\). Then \(F_w\) is **injective on \(O_w\)**. The exact number of words missing at the second step is
\[
        2m_w-E_w,\qquad 0\le E_w=O((4/3)^w).
\]
Thus the ratio of second-step to first-step loss tends to two, even though the fraction missing still tends to zero. This is about all labeled ring inputs at two steps, not longer-time behavior or the single-seed orbit.

For the first-step census see [the directionwise Jacobian transport](./rule30-directionwise-jacobian-collision-transport.md), which gives \(m_w=(\operatorname{tr}H^w+1)/2-\mathbf1_{3\mid w}\), where \(H\) has characteristic polynomial \(x^3-x^2-2\). [Gauss's periodic lift](https://github.com/eliottcassidy2000/math/commit/2805c624d79cb4f2bd40ea6d7c17ad2d8b00d096) studies the same missing words by doubling the *spatial* period. Here the period stays fixed and we double *time*.

## Closed finite certificate for injectivity on missing words

Use the three-state backward decoder with \(A=00,B=01,C=\{10,11\}\), \(T_0=(A,C,C)\), \(T_1=(C,A,B)\). A word is missing exactly when its right-to-left decoder has no fixed point, since the first decoder letter merges the two actual representatives of \(C\) and lifts every fixed quotient state uniquely.

A letter \(a\in\{0,1,2,3\}\) stores a pair of input bits \(x_i+2y_i\). When scanning a possible pair of colliding input words from left to right, keep:

1. the first two letters \(p,q\) and the most recent two \(a,b\);
2. the accumulated backward transformations of \(x,y\);
3. a bit for whether the two inputs have already differed.

Appending \(c\) is allowed exactly when the literal Rule 30 values at the center of \((a,b,c)\) agree for the two inputs. It **prepends** the new decoder letter, so a stored map \(g\) becomes \(g\circ T_c\) (using the appropriate bit of \(c\)). A constant decoder map can be discarded if that input is required to be an orphan: every continuation stays constant and has a fixed point. Finally impose the two independent seam tests on \((a,b,p)\) and \((b,p,q)\). Test distinctness and absence of decoder fixed points at acceptance.

Closing the transition graph from all sixteen length-two initials gives 595 states when both words are required to be orphans and **no accepting state**. The replay regenerates this finite transition graph from the local rule and checks every reachable state, so this certifies all widths rather than just the widths of the literal census. The same construction dropping the decoder for \(y\) gives 514 states, 75 of which can reach acceptance.

## Exact and asymptotic second loss

Let \(E_w\) count ordered collision pairs \((x,y)\) with \(x\) an orphan and \(y\ne x\). At most one orphan occurs in each fiber by the certificate. In fact no triple fiber contains an orphan: the only possible triple output is all ones, whose inputs are the three rotations of repeated \(100\). The decoder for one period \(100\) fixes \(B\), as does every power, and then rotations are also in the image. Therefore every orphan mapping into a nonsingleton fiber has exactly one other, non-orphan, input in that fiber, and contributes one to \(E_w\). After one more step the initially missing set is still missing, and each other missing target has lost its unique orphan predecessor. This gives \(2m_w-E_w\).

For completeness the 514-state transfer gives a rational count. In width grading it is
\[
\sum_{w\ge3}E_w z^w=z^2\left(\frac{1+z+6z^2+4z^3+4z^4-5z^5-4z^6-5z^7-2z^8-2z^9-z^{10}-z^{11}}{1+z+z^2-2z^3-2z^4-4z^5-z^6-z^7+2z^8+z^9+2z^{10}+z^{11}+z^{12}}-1\right).
\]
The subtraction removes the auxiliary length-two coefficient. The code checks the polynomial identity in exact arithmetic for the transfer sequence including length two. Past degree twelve its residual is a fixed linear functional of successive transfer powers; 514 consecutive zero coefficients there suffice by Cayley–Hamilton. The series begins \(E_3,\ldots,E_{12}=0,5,1,0,8,1,9,11,1,28\). In particular at width four the second step loses no further rows, while at width six it loses exactly as many as the first.

A bound not requiring any root calculations: in the live 75-state transfer the maximum row sum for 100 transitions is 3,059,961,912,096, strictly less than \((4/3)^{100}\), verified by iterating the all-ones vector. Submultiplicativity of maximal row sums gives the claimed bound for all widths. The one-step rate is strictly larger: its growth base is the Perron root \(1.69562\ldots\) of \(x^3-x^2-2\).

## Replay

This checks the entire finite state certificate, the all-width rational identity and growth bound, and additionally checks the two forward images and injectivity on orphans by enumerating 1,048,568 literal ring inputs through width nineteen.

```js
const T=[[0,2,2],[2,0,1]], ID="012",
 ap=(g,b)=>T[b].map(s=>g[s]).join(""),orp=g=>[...g].every((b,i)=>+b!==i),
 eq=(a,b,c)=>((a&1)|0)^(((b|c)&1)|0) ^ ((a>>1)|0)^(((b|c)>>1)|0);
const diff=t=>((t&1)!==(t>>1))?1:0;
function make(both){
 const a=[], ids=new Map, next=[], accept=[], init=[];
 function id(s){const k=s.join(",");if(!ids.has(k)){ids.set(k,a.length);a.push(s);}return ids.get(k);}
 for(let p=0;p<4;p++)for(let q=0;q<4;q++)init.push(id([p,q,p,q,ap(ap(ID,p&1),q&1),both?ap(ap(ID,p>>1),q>>1):"",diff(p)|diff(q)]));
 for(let i=0;i<a.length;i++){
  const [p,q,u,v,g,h,d]=a[i];
  accept[i]=!!(d&&!eq(u,v,p)&&!eq(v,p,q)&&orp(g)&&(!both||orp(h)));
  next[i]=[];
  for(let j=0;j<4;j++)if(!eq(u,v,j)){
   const b=ap(g,j&1),c=both?ap(h,j>>1):"";
   if(b[0]===b[1]&&b[0]===b[2]||both&&c[0]===c[1]&&c[0]===c[2])continue;
   next[i].push(id([p,q,v,j,b,c,d|diff(j)]));
  }
 }
 return {a,init,next,accept};
}
const single=make(false),both=make(true);
let v=single.a.map(()=>0n);for(const i of single.init)v[i]++;
const rows=[];
for(let w=2;w<=540;w++){
 rows[w]=v.reduce((x,c,i)=>x+(single.accept[i]?c:0n),0n);
 const z=v.map(()=>0n);
 for(let i=0;i<v.length;i++)for(const j of single.next[i])z[j]+=v[i];
 v=z;
}

const check=x=>{if(!x)throw Error("failed");};
check(single.a.length===514&&both.a.length===595&&both.accept.every(x=>!x));
const den=[1,1,1,-2,-2,-4,-1,-1,2,1,2,1,1],num=[1,1,6,4,4,-5,-4,-5,-2,-2,-1,-1];
for(let i=0;i<rows.length-2;i++){
 const n=den.reduce((s,c,j)=>s+(i>=j?BigInt(c)*rows[i+2-j]:0n),0n);
 check(n===BigInt(num[i]??0));
}
const live=single.accept.slice();
for(let j=0;j<single.a.length;j++)for(let i=0;i<live.length;i++)
 if(single.next[i].some(k=>live[k]))live[i]=true;
check(live.filter(Boolean).length===75);
let N=live.map(b=>b?1n:0n);
for(let k=1;k<=100;k++)N=single.next.map((t,i)=>live[i]?t.reduce((s,j)=>s+N[j],0n):0n);
const max=N.reduce((a,b)=>a>b?a:b,0n);
check(max===3059961912096n&&3n**100n*max<4n**100n);
let literal=0;
for(let w=3;w<=19;w++){
 const n=1<<w,m=n-1,
 F=x=>(((x<<1)|(x>>(w-1)))^(x|((x>>1)|((x&1)<<(w-1)))))&m;
 const f=new Uint8Array(n),b=new Uint8Array(n),used=new Uint8Array(n);
 for(let x=0;x<n;x++)f[F(x)]++;
 let o=0,a=0,m2=0;
 for(let x=0;x<n;x++)if(!f[x]){const y=F(x);check(!used[y]);used[y]=1;
  o++;a+=f[y]-1;
 }else b[F(x)]=1;
 for(let y=0;y<n;y++)if(!b[y])m2++;
 check(BigInt(a)===rows[w]&&m2===2*o-a);
 literal+=n;
}
console.log({literal,live:live.filter(Boolean).length,max:String(max),coeff:rows.slice(3,16).map(String)});
```
