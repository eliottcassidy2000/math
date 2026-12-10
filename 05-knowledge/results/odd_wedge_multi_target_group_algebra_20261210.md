# Multi-target wedge ranks detect principal-unit torsion

**Status:** exact binary ranks for every union of carry targets when the base modulus is even and both base inputs are odd; integral Smith form for two targets. This complements the [single-target depth cut](hardy_tiling_rank_and_deep_wedge_period_20261210/README.md). It does not treat the even-even strip or infer any Collatz dynamics.

Let $M$ be even, $a,b$ odd, $L=2^d$, and write $ab=Mq+r$ with centered remainder. For a set of carry targets $S\subseteq\mathbf Z/L$, mark $(j,k)$ when $(a+Mj)(b+Mk)\equiv r+Mt\pmod{ML}$ for some $t\in S$. Put $v=v_2(M)$, $P=2^{v+d}$, and $z_t=(r+Mt)/r\pmod P$. These ratios exhaust the group $G=1+2^v\mathbf Z/P$ without repetition.

## One common relabeling for every mask

Use $(a+Mj)/r$ for the row label after multiplying it by $b$, and $b/(b+Mk)$ for the column label, modulo $P$. Both labels run through $G$: the row starts at $ab/r\in G$, and the column starts at 1. The condition modulo the odd part of $M$ is automatic. The resulting entry is 1 iff the row label divided by the column label is one of the $z_t$. The matrix is therefore multiplication by the sum of the corresponding basis elements in the group ring of $G$, with the same relabeling for every target set.

## Exact binary rank

Use $\nu(f)=\operatorname{ord}_{x+1}(f)$ and $\nu(0)=\infty$.

* If $v\ge 2$, the generator $1+2^v$ identifies $G$ with the cyclic group of size $L$. Write $f$ for the exponent polynomial of the marked elements. The rank is $L-\min(L,\nu(f))$, by multiplication modulo $x^L-1=(x+1)^L$.
* If $v=1$, $G=\langle -1\rangle\times\langle 5\rangle$, and the second factor has size $N=L/2$. Let $f_0,f_1$ encode the positive and negative elements in powers of 5. Put $a_*=f_0+f_1$, $b_*=f_1$, $\alpha=\nu(a_*)$, and $\beta=\min(\alpha,\nu(b_*))$. Define $\gamma=2\alpha-\beta$ if $a_*\ne 0$, and $\gamma=\infty$ otherwise. The rank is $L-\min(N,\beta)-\min(N,\gamma)$.

The unit decompositions follow by squaring: $v_2((1+2^v)^{2^i}-1)=v+i$ for $v\ge2$, and exactly one sign of an odd residue is 1 mod 4. See also [Poonen's arithmetic geometry notes, §14.2](https://math.mit.edu/~poonen/782/782notes.pdf#page=18). For the product-case rank, encode the sign basis element as $1+\varepsilon$ with $\varepsilon^2=0$. In the basis $(1,\varepsilon)$ the multiplication matrix over $\mathbf F_2[x]$ has diagonal $(a_*,a_*)$, lower off-diagonal $b_*$ and upper off-diagonal zero. Its first Smith divisor is $\gcd(a_*,b_*)$ and its second is $a_*^2/\gcd(a_*,b_*)$ if $a_*\ne 0$, zero otherwise. If both polynomials vanish both divisors are zero. Reduce the unimodular operations modulo $(x+1)^N$ to obtain the formula.

Odd-cardinality masks are binary invertible and even-cardinality masks binary singular. Integral invertibility is different: in the cyclic group of size four, the mask $1+x+x^2$ has determinant 3, by multiplication at the fourth roots of unity.

## Two targets: integral Smith form and a failure of the naive depth invariant

For distinct targets $t_1,t_2$, let $o$ be the order of $u=z_{t_2}/z_{t_1}$ in $G$. The matrix is integrally equivalent to identity plus the permutation translating by $u$. Its $L/o$ cycles all have even length $o$. The cokernel relations identify successive generators with alternating signs, leaving one free generator per cycle and no torsion. The integer Smith form has $L-L/o$ ones and $L/o$ zeros.

Explicitly, for $u\equiv 1\pmod4$ we have $o=2^{\max(v+d-v_2(u-1),0)}$. For $u\equiv -1\pmod4$, use the order-two sign and the cyclic component $-u$ to get $o=2^{\max(1,v+d-v_2(u+1))}$. The valuations may be capped at $v+d$.

When $v\ge2$, the rank therefore depends only on $v_2(t_2-t_1)$. But for $M=2$, $a=b=1$, $d=3$, the centered remainder is $-1$. The pairs $\{0,7\}$ and $\{0,5\}$ both have odd separation, yet give ratios 3 and 7 mod 16 of orders 4 and 2, and ranks 6 and 4. Every constituent exact-target block has rank 8. The rank drop reads torsion invisible to the separate depth cuts.

## Replay

Node.js. Exhausts masks through depth 3 for the displayed moduli and odd addresses, samples larger masks, and tests two-target orders independently by multiplication. Expected `{ checks: 73500, pairs: 9520 }`.

```js
const mod=(a,m)=>(a%m+m)%m;
const val=a=>{if(!a)return Infinity;let v=0;while(a%2===0){a/=2;v++;}return v;};
const order=(a,m)=>{let y=a,n=1;while(y!==1){y=y*a%m;n++;}return n;};
const nu=f=>{if(!f)return Infinity;let n=0;while(true){let q=0,r=f;for(let i=31-Math.clz32(r);i>0;i--)if(r&(1<<i)){q^=1<<(i-1);r^=3<<(i-1);}if(r)return n;f=q;n++;}};
function rank(rows,L){let A=rows.slice(),n=0;for(let c=0;c<L;c++){let p=n;while(p<L&&!(A[p]&(1<<c)))p++;if(p===L)continue;[A[n],A[p]]=[A[p],A[n]];for(let i=n+1;i<L;i++)if(A[i]&(1<<c))A[i]^=A[n];n++;}return n;}
let checks=0,pairs=0,state=28431;
for(let M=2;M<=14;M+=2)for(let a=1;a<M;a+=2)for(let b=1;b<M;b+=2)
for(let d=1;d<=5;d++){
 const L=2**d,v=val(M),q=Math.floor((a*b+M/2)/M),r=a*b-M*q,P=2**(v+d);
 const inv=Array.from({length:P},(_,i)=>i).find(i=>mod(i*r,P)===1);
 const index=Array.from({length:L},(_,t)=>mod((r+M*t)*inv,P));
 const map=new Map();let g=1,N=v===1?L/2:L;
 for(let k=0;k<N;k++){map.set(g,[0,k]);if(v===1)map.set(mod(-g,P),[1,k]);g=g*(v===1?5:1+2**v)%P;}
 const tv=Array.from({length:L},(_,j)=>Array.from({length:L},(_,k)=>mod(q+b*j+a*k+M*j*k,L)));
 const masks=d<=3?Array.from({length:2**L},(_,i)=>i):Array.from({length:96},()=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state;});
 for(let t=1;t<L;t++)masks.push((1|(1<<t))>>>0);
 for(const S of masks){
  let f=[0,0];for(let t=0;t<L;t++)if((S>>>t)&1){const [e,k]=map.get(index[t]);f[e]|=1<<k;}
  const rows=tv.map(rr=>rr.reduce((acc,t,k)=>acc|(((S>>>t)&1)<<k),0));
  const actual=rank(rows,L),mu=nu(f[0]^f[1]),beta=Math.min(mu,nu(f[1]));
  const expected=v>=2?L-Math.min(L,nu(f[0])):L-Math.min(N,beta)-Math.min(N,mu===Infinity?Infinity:2*mu-beta);
  if(actual!==expected)throw Error([M,a,b,d,S,actual,expected]);checks++;
  if((S&1)&&(S>>>1)&&!( (S>>>1)&((S>>>1)-1))){const t=32-Math.clz32(S>>>1);if(actual!==L-L/order(index[t],P))throw Error('pair');pairs++;}
 }
}
console.log({checks,pairs});
```
