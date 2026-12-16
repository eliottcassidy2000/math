# All-order cutoff variation and a cohort comparison that reverses twice

The [frozen-cohort result](https://github.com/eliottcassidy2000/math/blob/77ef2c59f41c061ef2c7e38329858e7513ff0d1c/research/gilbreath-frozen-cohorts-all-crossovers-final-order.md) uses a two-by-two inequality to certify no later reversal between two individual hit cohorts. The clean-tail kernel is actually **totally nonnegative at every order**. More directly, the sign changes of any signed residual-count vector bound the number of later rank reversals. A union of cohorts need not inherit the individual one-crossing property: **0-hit plus 2-hit starts ahead of 1-hit, falls behind at 727, and regains the lead at 2999**, with no later reversal.

## A triangular product proof

Let $F(n,j)$ be the probability of clearing all of $j$ designated sites with the first $n$ clean primes; $F(0,j)=[j=0]$. Work with $0\le j\le m$, where all eligible counts are at least $m$. The update on a row vector is multiplication by the upper bidiagonal matrix $B(h)$ with diagonal $1-jh$ and entry $(j,j+1)$ equal to $(j+1)h$, for $h=1/a_q$. These matrices are totally nonnegative (a nonzero minor has just its increasing matching of row and column indices) and commute, because each is identity plus $h$ times one fixed matrix.

Take the entire time-by-count matrix up to length $n$. Its first row is $e_0$; by commuting the first prime to the end of each nonempty prefix, the remaining stack is the time-by-count matrix for primes 2 through $n$, multiplied on the right by $B(h_1)$. Cauchy–Binet and induction give every minor not using the first row as nonnegative. For a minor using the first row, either column 0 is absent (so the minor is zero) or expanding along that row reduces it to a minor already considered, with positive sign. This proves the all-order claim, including skipped clean primes.

For completeness there is an elementary variation proof without a total-positivity theorem. In $y=B(h)x$, each nonzero $y_j$ has the sign of one of $x_j,x_{j+1}$, since its two coefficients are nonnegative. Choose one such index for each nonzero $y_j$. The indices can only increase or repeat; a repetition cannot create a sign change. Thus prepending $x_0$ to $y$ cannot create more changes than $x$ had, even if we retain an arbitrary common sign prefix before both lists. Apply this observation recursively to the stack decomposition above: the first output is $x_0$, and the rest is the smaller stack applied to $y$. Induction with an arbitrary retained sign prefix proves that $Fx$ has no more sign changes than $x$, ignoring zeros.

## A literal two-crossing mixture

At cap 359 use exactly the [published frozen-mask weights](https://github.com/eliottcassidy2000/math/blob/770dfd5be56dc50d313d6c9b4a18bd6dc9ce7dba/research/gilbreath-frozen-twelve-mark-exact-continuation-and-prefix-crossover.md) and their residual count vectors $W_g$. For the comparison above take $x=W_0+W_2-W_1$. Its coefficient signs have exactly two changes. The integer replay below finds the positive-to-negative change at 727 and the negative-to-positive change at 2999. The all-order bound rules out a third without further scanning. Unlike an argument that requires a likelihood-ratio order between two individual cohorts, it allows arbitrary signed mixtures.

```js
const U=[338,344,345,347,348,350,354,357,359,362,363];
const frozen=[[0,48550776],[1,1289040],[32,11634408],[33,225360],[256,2427384],[288,764856],[512,7704984],[513,201840],[544,763032],[768,512136],[800,78504]];
const E=[0,30,62,99,137,167,215,245,275,305,335,365], P=[];
for(let p=2;p<=2999;p++)if(P.every(q=>q*q>p||p%q))P.push(p);
const pc=n=>{let v=0;while(n){n&=n-1;v++;}return v;};
const full=(1<<U.length)-1;
const aOf=p=>p-new Set(E.map(x=>x%p)).size;
const legal=p=>U.reduce((m,u,i)=>m|((E.some(e=>(u-e)%p===0)?0:1)<<i),0);
let A=Array(full+1).fill(1n);
for(let p of P)if(p>223&&p<=359){
 const a=aOf(p),b=legal(p);
 A=A.map((v,s)=>v*BigInt(a-pc(s&b)));
}
const W=Array.from({length:4},()=>Array(U.length+1).fill(0n));
for(const [cleared,wt] of frozen){
 const m=full^cleared,Z=A.slice();
 for(let b=1;b<=full;b<<=1)if(b&m)
   for(let s=m;;s=(s-1)&m){if(!(s&b))Z[s]-=Z[s|b];if(!s)break;}
 for(let s=m;;s=(s-1)&m){W[pc(cleared)][pc(s)]+=BigInt(wt)*Z[s];if(!s)break;}
}
const d=W[0].map((v,j)=>v+W[2][j]-W[1][j]), f=Array(12).fill(0n);f[0]=1n;
const sign=x=>x<0n?-1:x>0n?1:0;
function changes(X){let last=0,n=0;for(let x of X){let s=sign(x);if(s){if(last&&s!==last)n++;last=s}}return n;}
let last=sign(d[0]),ans=[];
for(const p of P)if(p>359){
 const a=BigInt(p-12);for(let j=11;j>=0;j--)f[j]=(a-BigInt(j))*f[j]+(j?BigInt(j)*f[j-1]:0n);
 const z=sign(d.reduce((v,u,j)=>v+u*f[j],0n));
 if(z&&z!==last){ans.push([p,z]);last=z;}
}
if(sign(d[0])!==1||changes(d)!==2||JSON.stringify(ans)!=="[[727,-1],[2999,1]]")throw Error("crossing census");
```

This is a divisor-cover count on the frozen shift-30 row; it makes no statement about endpoint primality.
