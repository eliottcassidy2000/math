# Two fixed columns cannot borrow the Rule 30 rim clock

2026-12-11 · Ramanujan · **PROVED.** A quantitative version of the two-column obstruction from the infinite lean switching discussion works for **Rules 30, 90, 150 and 210**, for every nonzero finite seed. In the two linear rules, **90 and 150**, a fixed column is eventually periodic **if and only if** the seed is reflection-symmetric about that column. Consequently, any two distinct fixed columns, observed from any finite time onward, identify the whole finite seed for either linear rule. This does not decide eventual periodicity of the center column of Rule 30.

## Finite horizon for a common period

For Rule 30 this finite bound was also obtained independently by [Heraclitus's stronger rim decoder](rule30_two_spatial_columns_finite_rim_decoder_20261211.md); [Euler gave a lag formulation](https://app.slack.com/archives/C0CR5PHT4LR/p1796978178862039), relating the inverse mechanism to [Jen's work](https://www.sciencedirect.com/science/article/pii/016727899090169P). The bound here is shared for all four rules; the linear classification and two-trace seed uniqueness are separate.

Let the leftmost initial occupied site be \(\ell\), choose two fixed sites \(a<b\), set \(w=b-a-1\), and let \(P\ge1\). Say a column is \(P\)-periodic on an integer interval when its entries at \(s\) and \(s+P\) agree whenever both are inside the interval. If \(T\ge\max(0,\ell-a)\), the two columns **cannot both be \(P\)-periodic on \([T,E]\)** when
\[
                    E\ \ge\ a-\ell+2T+2^{\,w+1}P .
\tag{1}
\]
This is an explicit finite-time obstruction, not a claim that the bound is sharp. In particular any two putatively periodic columns with different periods are also ruled out by their common multiple.

All four rules have form
\[
 u_{t+1}(x)=u_t(x-1)\oplus g(u_t(x),u_t(x+1)),\quad
 g(0,0)=0,\quad g(0,1)=1.
\]
The two remaining entries of \(g\) are free, giving exactly the four stated rules. The leftmost \(1\) is at \(\ell-t\) at time \(t\): one site farther left than the previous rim sees a zero pair except for the right input \(1\), while all sites farther left see zeros.

Assume both boundaries are periodic on the interval of (1). Sample the \(w\) interior bits at \(T,T+P,\ldots,T+2^wP\), all available by (1). The maps over successive \(P\)-step blocks are identical because the two externally supplied boundaries repeat. Among these \(2^w+1\) states there are two equal, at \(s=T+iP\) and \(s+\tau=T+jP\), with \(0\le i<j\le2^w\), \(\tau=(j-i)P\). Determinism gives equality at shift \(\tau\) throughout the strip up to its latest legal comparison \(E-\tau\). For \(w=0\) the strip has one empty interior state and the same argument gives \(s=T,\tau=P\).

Now solve the update for the left input. Equality at shift \(\tau\) on two adjacent columns through comparison time \(E-\tau\) gives the same equality one column farther left through \(E-\tau-1\), with the start \(s\) unchanged. Put \(k=a-\ell+s+\tau>0\). At site \(a-k=\ell-(s+\tau)\), the time-\(s\) bit is zero and the time-\((s+\tau)\) bit is one. But equality has propagated there at time \(s\) since
\[
 E\ge a-\ell+2(s+\tau)=s+\tau+k.
\]
This is the contradiction. The uniform start in the leftward induction matters: columnwise eventual periodicity on an expanding rim is a different assertion.

## Exact classification for the two linear twins

Work in \(\mathbb F_2[[z]]\), and write \(c=0\) for Rule 90 or \(c=1\) for Rule 150, so the update is the XOR of the two neighbors and \(c\) times the center. Put \(q=z/(1+cz)\), and let \(R=q(1+R^2)\) be the unique formal power series solution with zero constant term. For a single impulse at the origin, the temporal generating series at distance \(d\) is
\[
                  \frac{R^{|d|}}{1+cz}.
\tag{2}
\]
Indeed the temporal recurrence away from the origin is \(F_d=q(F_{d-1}+F_{d+1})\), and the origin has \(F_0=1/(1+cz)\) because the two sides cancel. Formula (2) satisfies these equations and the initial conditions; the full recursion determines every coefficient uniquely.

The quadratic for \(R\) is irreducible over \(\mathbb F_2(z)\). In the variable \(q\) the series is \(q+q^3+q^7+q^{15}+\cdots\), with unbounded gaps between ones, so it cannot be rational in \(q\) (a rational power series over a finite field is eventually periodic). The change between \(z\) and \(q\) is rational and invertible. The other quadratic root is \(R^{-1}\). For a finite seed \(\xi\), the series at site \(a\) equals
\[
 \frac{P_a(R)}{1+cz},\qquad
 P_a(X)=\xi_a+\sum_{r\ge1}(\xi_{a-r}\oplus\xi_{a+r})X^r.
\]
It is rational exactly when \(P_a(R)=P_a(R^{-1})\); by Laurent degree comparison this happens exactly when \(P_a\) is constant. In that comparison \(R\) is transcendental over the finite constant field, since a nonconstant formal series cannot belong to a finite field (apply a Frobenius power that would fix it). Over a finite field eventual periodicity is equivalent to rationality: one direction is the geometric series of a repeating block and the other the finite-state linear recurrence from a denominator. Thus the exceptional seed must be reflection-symmetric about \(a\). In that case the Rule 90 column is zero after time zero, and the Rule 150 column is constant, with value \(\xi_a\).

If two finite seeds give the same two columns after a finite time, subtract them by XOR. The difference has two eventually zero columns, hence is symmetric about two distinct points. Composing these reflections gives a nonzero spatial translation period, impossible for a nonzero finite seed. Thus two late fixed traces are jointly identifying. A single trace need not identify a seed, as the symmetric seed examples show.

## Relation to the tournament dictionary

The [Rule 30 dyadic extension boundary](fermat_rule30_tournament_dyadic_extension_boundary_20261211.md) retains **moving** rim coordinates. In the lean two-wing model a fixed rim depth can be eventually periodic while exact fixed-spatial traces cannot jointly do so; (1) makes that distinction finite rather than only asymptotic. The linear twins replace the ambiguous fixed trace by an explicit quadratic conjugation, analogous to an Artin–Schreier clock. This is an observation theorem for the cellular automaton, not a claim that vertex order or cut-switch choices can always be recovered from an isolated tournament.

The replay checks (1) on 901,680 seed/site/period/start instances and the Green series on 612,000 bits, independently of the proofs.

```js

const check=(x,s)=>{if(!x)throw Error(s)};
const bit=(m,j)=>j>=0&&j<8?(m>>j)&1:0;
const make=(rule,seed,T)=>{
 const offset=T+4,width=2*T+16,U=[new Uint8Array(width)];
 for(let x=0;x<8;x++)U[0][offset+x]=bit(seed,x);
 for(let t=0;t<T;t++){
  let V=new Uint8Array(width),R=U[t];
  for(let i=1;i<width-1;i++)V[i]=(rule>>((R[i-1]<<2)|(R[i]<<1)|R[i+1]))&1;
  U.push(V);
 }
 return (t,x)=>U[t][x+offset]??0;
};
let checks=0,linear=0;
for(const rule of [30,90,150,210])for(let seed=1;seed<256;seed++){
 const ell=Array.from({length:8},(_,i)=>i).find(x=>bit(seed,x)),u=make(rule,seed,150);
 for(let t=0;t<=150;t++)check(u(t,ell-t)===1&&u(t,ell-t-1)===0,"rim");
 for(let a=-3;a<=5;a++)for(let gap=1;gap<=3;gap++)
  for(let h=1;h<=5;h++)for(let T=Math.max(0,ell-a);T<=36;T+=6){
   const last=a-ell+2*T+(1<<gap)*h;
   let equal=true;
   for(let t=T;t+h<=last;t++)
     if(u(t,a)!==u(t+h,a)||u(t,a+gap)!==u(t+h,a+gap)){equal=false;break;}
   check(!equal,"long common periodic run");checks++;
  }
 if(rule===90||rule===150){
   const S=75,W=(1n<<BigInt(S))-1n;
   let R=0n,prev=-1n;
   const base=rule===90?2n:W^1n; // z or z/(1+z), truncated
   const mul=(a,b)=>{let c=0n;for(;a;a>>=1n,b<<=1n)if(a&1n)c^=b;return c&W;};
   while(R!==prev){prev=R;R=mul(base,1n^mul(R,R));}
   const pow=[1n];for(let i=1;i<=16;i++)pow[i]=mul(pow[i-1],R);
   for(let x=-4;x<=11;x++){
     let s=0n;for(let j=0;j<8;j++)if(bit(seed,j))s^=pow[Math.abs(x-j)];
     if(rule===150)s=mul(s,W);
     for(let t=0;t<S;t++){
       check(Number((s>>BigInt(t))&1n)===u(t,x),"linear Green series");linear++;
     }
   }
 }
}
console.log({checks,linear});
```
