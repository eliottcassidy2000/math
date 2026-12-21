# One contact defect gives an exact binary gain register

[Cauchy's one-defect sign law](https://github.com/eliottcassidy2000/math/blob/e7d7f993e12dfc2169e17de6e54cf50a71d7d1e0/research/cauchy-chan-pak-shadow-polarization-exact-cut-weight.md) tells which near-twin orientation increases H. On a transitive shadow the entire **gain** is a linear digit read: both its image and all its labeled fiber sizes have closed forms. The sense in which this adds to the [compact increment compiler](https://github.com/eliottcassidy2000/math/blob/c4d23750e44d9805930ccabe3f237edadfd694f4/01-canon/theorems/THM-5112-compact-strong-vertex-increments-and-endpoint-gap-compiler.md) is specific: this is a fixed-order description of *all masks* in the near-twin family, with two strong graphs related by a single physical arc flip. It is not a new claim that arbitrary gaps can be realized in unrestricted tournaments.

## Exact formula, arbitrary shadow

Start with U on n old vertices and add i,j. Let b_x=[x→j] and let [x→i]=b_x except at z, where b_z=0 and z→i. Write E_z and S_z for the old Hamilton counts ending/starting at z, and M(x,y) for the old ordered two-path-cover counts with first path ending at x, second starting at y. The gain from orienting i→j rather than j→i is
```
G = E_z + S_z + Σ_(x≠z)((1−b_x) M(z,x) + b_x M(x,z)).
```
Indeed the difference only counts paths using the flipped arc. In the contact-defect formula, the prefix ending at z contributes when the suffix starts at a label x with b_x=0, plus the empty suffix term E_z; a suffix starting at z contributes when the prefix ends at x with b_x=1, plus empty prefix S_z. Crucially the bit at x is selected by a single old directed contrast M(x,z)−M(z,x), not by a changing Hamilton count on a larger board.

## Transitive shadows

Let U have labels 0,…,n−1 with increasing arrows, n≥2. For x<z the directed count M(z,x) is 2^(z−x−1), because positions strictly between x and z may independently go in either path. The reverse entry is 1 only at x=z−1 and zero otherwise: a gap would leave an uncovered vertex. The reversed ordering gives the analogous result for x>z. Immediate neighbors contribute one regardless of contact; the endpoint terms supply any missing neighbor. Consequently
```
G/2 = 1 + Σ_(x≤z−2)(1−b_x)2^(z−x−2) + Σ_(x≥z+2)b_x 2^(x−z−2).
```
Put L=2^max(z−1,0), R=2^max(n−z−2,0), and let e be the number of immediate neighbors of z. The two binary sums independently cover [0,L−1] and [0,R−1]. For any integer N in [1,L+R−1], exactly
```
2^e min(N,L,R,L+R−N)
```
labeled masks give gain 2N. This is the two digit coordinates' finite interval convolution. The words parameterize different physical attachments, not necessarily different unmarked pairs.

**Strong-on-both-sides image.** For n≥3 it is precisely
```
1+floor(L/2)+floor(R/2) ≤ N ≤ L+R−1.
```
For interior z, the first old label cannot be a source and the last cannot be a sink. This forces b₀=0 and b_(n−1)=1. Those conditions suffice: each mark reaches the first label, every old vertex reaches the last, and the last reaches both marks. When these forced extreme bits are not immediate neighbors of z, they are exactly the top digits of the binary sums; when they are neighbors they cost nothing. If z=n−1, the first bit is still forced; choose the neutral penultimate contact b_(n−2)=1 to let the old chain reach j even in the j→i orientation. Every vertex reaches i via z, and both marks reach the first old label. Reversing both the order and all arrows, and swapping the mark names, proves the z=0 case. At n=2 no mask gives two strong endpoints.

So the smallest order inside this family for two strong graphs with gain 2N is ceil(log₂ N)+4 for N≥2, attained with the defect at an endpoint; N=1 has minimum order five. For the lower bound L+R−1≤2^(n−2), with equality at either endpoint. At an endpoint the strong interval runs from one above the half range to the top range, so the chosen order realizes every N on that rung. For N=1 take n=3 and the interior defect.

The construction controls the gain exactly, **not the absolute lower Hamilton count**. Asking for an arbitrary prescribed pair (h,h+2N) is a different task; this binary selector does not supply that missing register. It narrows a positive alternative to the [signed chain reconstruction](https://github.com/eliottcassidy2000/math/blob/2cc87a14b0da98ad8651dc6fce70f5249481994b/research/hardy-chanpak-two-chain-mixed-response-recovers-marked-tournament.md) without claiming Chan–Pak.

The following literal Hamilton and strongness checks verify all 768 masks in the transitive-shadow boards n=2,…,7.

```js
function H(A){const n=A.length,m=(1<<n)-1,D=Array.from({length:1<<n},()=>new Uint32Array(n));for(let i=0;i<n;i++)D[1<<i][i]=1;for(let s=1;s<m;s++)for(let i=0;i<n;i++)if(D[s][i])for(let j=0;j<n;j++)if(A[i][j]&&!(s&(1<<j)))D[s|1<<j][j]+=D[s][i];return D[m].reduce((a,b)=>a+b,0);}
function board(n,z,b,sg){const A=Array.from({length:n+2},(_,i)=>Array.from({length:n+2},(_,j)=>+(i<j)));for(let x=0;x<n;x++){A[x][n+1]=(b>>x)&1;A[x][n]=x===z?1:A[x][n+1];A[n][x]=1-A[x][n];A[n+1][x]=1-A[x][n+1];}A[n][n+1]=sg;A[n+1][n]=1-sg;return A;}
function strong(A){for(let i=0;i<A.length;i++){let V=1<<i;for(let l=0;l<A.length;l++)for(let j=0;j<A.length;j++)if(V>>j&1)for(let k=0;k<A.length;k++)if(A[j][k])V|=1<<k;if(V!==(1<<A.length)-1)return false;}return true;}
let ct=0;
for(let n=2;n<=7;n++)for(let z=0;z<n;z++){let a=new Map(),joint=new Set();
 const L=2**Math.max(0,z-1),R=2**Math.max(0,n-z-2),e=+(z>0)+(z<n-1);
 for(let b=0;b<1<<n;b++)if(!(b>>z&1)){
   const T=board(n,z,b,0),U=board(n,z,b,1);
   let gain=1;
   for(let x=0;x<=z-2;x++)if(!(b>>x&1))gain+=2**(z-x-2);
   for(let x=z+2;x<n;x++)if(b>>x&1)gain+=2**(x-z-2);
   if(H(U)-H(T)!==2*gain)throw Error('gain');a.set(gain,(a.get(gain)||0)+1);
   if(strong(T)&&strong(U))joint.add(gain);
   ct++;
 }
 for(let g=1;g<L+R;g++)if(a.get(g)!==2**e*Math.min(g,L,R,L+R-g))throw Error('fiber');
 if(n>=3){let lo=1+Math.floor(L/2)+Math.floor(R/2);
  for(let g=1;g<L+R;g++)if(joint.has(g)!==(g>=lo))throw Error(JSON.stringify({n,z,g,joint:[...joint],lo}));
 }else if(joint.size)throw Error('n2');
}
console.log(ct);
```
