# Rule 30: unequal left and right edge-strip bounds

For the public single-cell orbit, let $N=2^k$, $k\ge3$. In the [late dyadic half comparison](https://github.com/eliottcassidy2000/math/blob/c24ba7aa82f7cbbb15c860f51196ca0d04925855/research/fermat-rule30-late-dyadic-half-edge-annihilator.md), the source cutoffs can be increased independently to

$$W_{\rm left}=3k-6,\qquad W_{\rm right}=\lfloor(3k+1)/2\rfloor.$$

Count distance zero at each wing. The center XOR at $N$ and $4N$ is the XOR of the two late-half source parities after removing those strips from each half. These are guaranteed cutoffs, not optimality claims. The difference arises from *reset versus integration* in the actual edge recurrences, not from the symmetric propagation kernel.

## Right wing: no three consecutive doublings

Let $b_j$ be the bit $j$ steps inward on the right wing, and let $P_j$ be the period of the entire prefix up through $j$. Its recurrence is $b_j'=b_j+(b_{j-1}\lor b_{j-2})$, with negative indices zero. The prefix is purely periodic; $P_j$ is $P_{j-1}$ or twice that. When it doubles, $b_j(t+P_{j-1})=1+b_j(t)$ for every $t$. The first three prefix periods are $1,2,2$.

Suppose successive coordinates $j-2,j-1$ doubled, and write $P=P_{j-2}$. The shift by $P$ flips $b_{j-1}$ and leaves $b_{j-2}$ unchanged. Accordingly the parity of the toggle at coordinate $j$ over $2P$ times is the parity of the number of zeros of $b_{j-2}$ in one $P$-block: pair times $t,t+P$, whose two OR bits sum to $1+b_{j-2}(t)$. That number of zeros is $P/2$ because coordinate $j-2$ also doubled. It is even for $P\ge4$. If $P=2$ then $j-2$ would have to be 1, but coordinate 2 does not double. Thus three successive doublings are impossible. After the first increase at 1, coordinate 2 does not increase, and among the next $j-2$ coordinates at most $\lceil2(j-2)/3\rceil$ increase. In particular $P_j\mid 2^{\lfloor(2j+1)/3\rfloor}$ for every $j\ge0$.

A source at inward right distance $j$ uses bits $j$ and $j-1$, so the stated right radius needs only the right prefix through $W_{\rm right}$. That radius gives a period dividing $N$.

## Left wing: a doubling forces two quiet coordinates

On the left the update is $a_j'=a_{j-2}+(a_{j-1}\lor a_j)$. Let $Q_j$ be the eventual prefix period. If $a_{j-1}$ has a 1 in the eventual period, the update at that time sets $a_j'$ independently of $a_j$, so the period map is constant and no doubling can occur at $j$. Hence a doubling requires $a_{j-1}=0$ throughout the eventual cycle. Then $a_j$ is nonzero on its cycle, and $a_{j+1}'=a_{j-1}+(a_j\lor a_{j+1})$ is 1 on every visit where $a_j=1$. Thus neither $j+1$ nor $j+2$ can double. Coordinates 1 and 2 settle to 1 and 0 respectively, so $Q_j\mid2^{\lfloor j/3\rfloor}$.

The prefix transient is at most $\sum_{i=0}^{j-1} Q_i$: at each step wait for the preceding prefix to settle, then at most one period for a reset (or start an already periodic permutation). For $j=3k-5$ the bound is at most $3(2^{k-2}-1)+2^{k-2}=N-3$. A source at left distance $j$ uses bits $j,j+1$, which is why the left radius is $3k-6$, one less than the controlled prefix. Its period divides $N$ and its transient ends before $N$.

The same source at distance $j$ and time $N+r$ or $2N+r$ now has matching bits, and the same transport coefficient from Frobenius as before because the eligible near-edge offsets satisfy $0\le j-1-2r<N$. The two banks cancel separately, without matching left bits to right bits.

## Replay

The following checks 355 individual ray comparisons on the actual single-seed orbit, and 14 aggregate comparisons by direct masked linear propagation. This tests the stated cutoffs, not their sharpness or any prize conclusion.

```js
function check(){
 const K=13,O=4*(1<<K)+1,start=1n<<BigInt(O);let x=start;const rows=[x];
 const bit=(v,j)=>Number((v>>BigInt(O+j))&1n);
 for(let t=1;t<=4*(1<<K);t++){x=(x<<1n)^(x|(x>>1n));rows.push(x)}
 function kernel(n,h){let ans=1n,b=7n,m=(1n<<BigInt(h+1))-1n;while(n){if(n&1){let v=0n;for(let a=0;a<=h;a++) if((b>>BigInt(a))&1n)v^=ans<<BigInt(a);ans=v&m}n>>=1;if(n){let v=0n;for(let a=0;2*a<=h;a++)if((b>>BigInt(a))&1n)v^=1n<<BigInt(2*a);b=v}}return Number((ans>>BigInt(h))&1n)}
 function coeff(N,j,sgn){let z=0;for(let r=0;2*r<j;r++){let s=N+r,i=sgn*(s-j);z^=bit(rows[s],i)*bit(rows[s],i+1)*kernel(N-1-r,j-1-2*r)}return z}
 let count=0,full=0;
 for(let k=3;k<=K;k++){
  const N=1<<k,wl=3*k-6,wr=Math.floor((3*k+1)/2);
  for(const [dir,w] of [[-1,wl],[1,wr]])for(let j=0;j<=w;j++){if(coeff(N,j,dir)!==coeff(2*N,j,dir))throw Error([k,dir,j]);count++}
  if(k<=9)for(const n of [N,2*N]){
   let v=0n,z=0;for(let s=n;s<2*n;s++){let q=0n;for(const [dir,w] of [[-1,wl],[1,wr]])for(let j=0;j<=w;j++)if(2*(s-n)<j){let i=dir*(s-j);if(bit(rows[s],i)&bit(rows[s],i+1))q|=1n<<BigInt(O+i)}v=v^(v<<1n)^(v>>1n)^q}
   for(const [dir,w] of [[-1,wl],[1,wr]])for(let j=0;j<=w;j++)z^=coeff(n,j,dir);if(z!==bit(v,0))throw Error([k,n]);full++;
  }
 }
 return {count,full}
}
console.log(check())
```
