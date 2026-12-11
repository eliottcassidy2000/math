# Triple Pollock coalescence closes at denominator depth two

In the unramified aligned degree-27 chart, with integral monic inner and outer factors, exact Cartesian label grid in each true outer fiber, individual reader degrees at most 13 and difference degree at most 11, **triple outer coalescence forces some denominator depth at least three**, whether the inner reduction is a cube or not. The two integral readers were already excluded [without the inner hypothesis](./kaczynski_pollock_triple_coalescence_both_integral_noncube_20261211.md). This note finishes the remaining cases; it does not exclude depth three or ramified charts in general.

## Squarefree case, and two nonintegral readers

[Euler's squarefree simple-root argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797032756159669) handles any positive depth and in fact does not require unramifiedness. At a simple reduction root of the primitive read \(K=3^d k\), divided differences of both \(K\) and \(u\) between roots reducing there are units after division by the parameter difference. The three distinct label reductions make the actual outer differences have valuation exactly \(d\). Dividing by \(3^d\) thus gives the same three distinct outer digits at all simple roots, with an affine bijection to the labels. There is only one such bijection because the trace-one label triple has no affine symmetry. Each true fiber would then use one exact label at the five or more simple roots, contrary to its multiplicity three. These divided-difference assertions hold in any finite extension of \(\mathbb Q_3\), using its maximal ideal for the residue.

Assume now cap two and nonsquarefree inner reduction. Use [Euler's cluster bounds](https://app.slack.com/archives/C0CR5PHT4LR/p1797032689363109) and [size-two calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797032721848939): all true clusters have size one or two, and at each size-two residue one read is constant across the six combined roots. Let \(r\) be the number of double residues and \(s=9-2r\) the number of simple inner residues. Both nonintegral readers, each scaled to be primitive, have a mandatory zero budget \(s+2r=9\): a double residue combines six roots so some exact label occurs twice. A reader constant at a double residue spends another four degrees. Thus each reader can be constant at at most one double residue. If \(r\ge3\) this is impossible. If \(r=1\) or 2, choose a reader constant at one double residue. Its entire spare budget is spent, so all \(s\ge5\) singleton residues are simple zeros of the reader and of the inner fiber. The preceding affine argument uses just these five singleton residues, not global squarefreeness. Contradiction.

## Mixed readers: all twelve local forms fail modulo nine

Use [Euler's aligned mixed-reader reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1797032791899109). After translating the common outer reduction to zero, the inner reduction is \(f=A^2B\), where \(A,B\) are squarefree coprime monic cubics, \(A\) is depressed, and the integral reader reduces to \(h^3\) with \(h\) of degree at most four. The roots of \(A\) carry the three distinct integral labels and \(h'\) vanishes at all three. In this setting \(h'\) is nonzero: otherwise \(h\) would be affine in \(t^3\) and injective, whereas each chart label must occur three times across clusters of sizes at most two. Therefore \(h\) has degree four and, for \(A=t^3+a_1t+a_0\), \(h'=\lambda A\). Reduction of \(h\) modulo \(A\) gives quadratic coefficient \(\lambda a_1\), and the sums of the roots, their cubes, and their squares are \(0,0,a_1\). The root labels have trace 1, so \(\lambda a_1^2=1\), forcing \(a_1\ne0,\lambda=1\). Thus \(h=t^4+c_3t^3+2a_1t^2+a_0t+c_0\).

The replay checks all these \(A,B,h\) over \(\mathbb F_3\), for each reduced label cubic \(L_i=X^3-X^2-i\) and divisibility \(A^2B\mid L_i(h)\). This only enlarges the candidate set: it does not need to filter the factor types or check coprimality. There are twelve survivors, all for \(i=2\). Set reference lifts \(u_0=f,\ k_0=h^3\bmod3,\ w_0=U^3\). Modulo 9 any \(u\)-coefficient perturbation has zero first-order effect on \(w(u)\), since \(w_0'\equiv0\bmod3\). The independent remaining changes are the fourteen coefficients of \((k-k_0)/3\) and three coefficients of \((w-w_0)/3\), all considered modulo 3. The chart polynomial is \(P_j(X)=-40X^3+25X^2+32259X+2j\) with \(j=2i\).

Monic division over the square-zero ideal \(3\mathbb Z/9\) makes the remainder affine in the seventeen changes. More explicitly if \(F_0=Q_0W_0+R_0\) then the first-order remainder change is the remainder of \(\Delta F-Q_0\Delta W\) modulo \(W_0\), with the factor 3 understood. The replay constructs each column by just changing one unit digit. For all twelve cases the coefficient matrix has rank 17 and adjoining the base remainder divided by 3 raises it to 18. None lifts even mod 9. This finishes the unramified triple collision at cap two, including the mixed case.


```js
function replay(){
const mod=(a,p)=>(a%p+p)%p;const trim=x=>{while(x.length&&!x.at(-1))x.pop();return x;};
const add=(a,b,p)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>mod((a[i]??0)+(b[i]??0),p)));
const mul=(a,b,p)=>{if(!a.length||!b.length)return[];const c=Array(a.length+b.length-1).fill(0);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]+=x*y));return trim(c.map(x=>mod(x,p)));};
const scale=(a,b,p)=>trim(a.map(x=>mod(x*b,p)));
const comp=(a,b,p)=>a.reduceRight((r,x)=>add(mul(r,b,p),[x],p),[]);
const rem=(a,b,p)=>{a=a.slice();let d=b.length-1;for(let i=a.length-1;i>=d;i--){const q=a[i];for(let j=0;j<=d;j++)a[i-d+j]=mod(a[i-d+j]-q*b[j],p);}return Array.from({length:d},(_,i)=>a[i]??0);};
const drop=(a,d)=>[...Array(d).fill(0),...a];
function rank(cols){const A=cols.map(v=>v.slice());let k=0;for(let j=0;j<27&&k<A.length;j++){let i=A.findIndex((r,i)=>i>=k&&r[j]);if(i<0)continue;[A[k],A[i]]=[A[i],A[k]];let l=A[k][j];A[k]=scale(A[k],l,3);for(let i=k+1;i<A.length;i++)if(A[i][j])A[i]=add(A[i],scale(A[k],-A[i][j],3),3);k++;}return k;}
const cb=[0,0,0,1], out=[];
for(let i=1;i<=2;i++)for(let a0=0;a0<3;a0++)for(let a1=1;a1<3;a1++)for(let b0=0;b0<3;b0++)for(let b1=0;b1<3;b1++)for(let b2=0;b2<3;b2++)for(let c0=0;c0<3;c0++)for(let c3=0;c3<3;c3++){
 const A=[a0,a1,0,1],B=[b0,b1,b2,1],U=mul(mul(A,A,3),B,3);
 const h=[c0,a0,mod(2*a1,3),c3,1];
 if(rem(comp([mod(-i,3),0,2,1],h,3),U,3).some(Boolean))continue;
 const K=comp(cb,h,3),W=comp(cb,U,9),P=[4*i,32259,25,-40],F=comp(P,K,9),R=rem(F,W,9);
 if(R.some(x=>x%3)) throw Error("remainder mod3");
 const cols=[];
 for(let j=0;j<14;j++){const R2=rem(comp(P,add(K,drop([3],j),9),9),W,9);cols.push(R2.map((v,z)=>mod(v-R[z],9)/3));}
 for(let j=0;j<3;j++){const R2=rem(F,comp(add(cb,drop([3],j),9),U,9),9);cols.push(R2.map((v,z)=>mod(v-R[z],9)/3));}
 out.push([i,A,B,h,rank(cols),rank([...cols,R.map(x=>x/3)])]);
}
return out;
}
const z=replay(); if(z.length!==12||z.some(r=>r[0]!==2||r[4]!==17||r[5]!==18)) throw Error('certificate');
```
