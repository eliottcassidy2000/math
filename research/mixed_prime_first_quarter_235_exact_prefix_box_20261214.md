# The first quarter in the {2,3,5} sheet bank is 45/4

The earlier [47/4 construction](https://github.com/eliottcassidy2000/math/blob/e1642a6dd7aba3a68e06b068203989611121a0fd/research/mixed_prime_quarter_cost_three_axis_trade_20261214.md) is not first. For the bank exactly {2,3,5}, the first normalized cost with reduced denominator four is **45/4**, with one discrepancy up to sign. This is an exhaustive finite result in the [exact sitewise norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md), not a solution of Erdős #600.

With B the unit alternating cube and T_p shifting it one level in the p-direction with multiplier p, the winner is **4B+T₂B+T₃B+T₅B**. The three directional sums, in array units, are 68, 72, 76; raw absolute mass is 62; the sum of sitewise maxima is 90. Hence the actual degree is 1350 (H=120), while taking the maximum only after summing would report normalized degree 19/2 instead of 45/4.

## Why the search box is exhaustive

Through budget 47/4, any prime-free b>1 has b≥7, so all three directions must be binary there by the high-slice bound. Such blocks have integral cost and cannot affect the first quarter. In b=1 the same bound restricts the exponent box to 0..4, 0..3, 0..2 respectively.

For an array with zero line sums, let c(i,j,k) be its **mixed prefix**, summing all entries through (i,j,k) in the three coordinates. The eight complementary orthants cut there have sums ±c, by the zero line sums. So the absolute mass is at least 8|c|. Also, the all-high orthant has all entries divisible by 2^i 3^j 5^k, since its indices start at i+1,j+1,k+1. Thus c is a multiple of that product and |c|≤47/4. Taking a discrete difference in all three coordinates reconstructs the array, equivalently adding the adjacent alternating cube at (i,j,k) with coefficient c. Conversely, each such cube individually obeys zero line sums and sitewise divisibility, so the box contains no illegal arrays. This leaves only nine adjustable prefixes. Reverse global sign to make the first nonzero coefficient positive.

## Reproduction (JavaScript)

The code returns cost in array units, so divide by eight. It visits 1,793,137 nonzero signed-normalized arrays. If a current partial sum exceeds the incumbent, further sites cannot reduce it.

~~~js
const F=(i,j,k)=>12*i+3*j+k, K=94;
const A=new Int32Array(60), C=new Int32Array(60);
const B=[], U=[], winners=[];
for(let i=0;i<4;i++)for(let j=0;j<3;j++)for(let k=0;k<2;k++){
  const w=2**i*3**j*5**k;
  if(8*w>K)continue;
  const s=[];
  for(let a=0;a<2;a++)for(let b=0;b<2;b++)for(let c=0;c<2;c++)
    s.push([F(i+a,j+b,k+c),w*(-1)**(a+b+c)]);
  B.push({w,s});
}
const axes=[[5,12],[4,3],[3,1]].map(([n,d])=>({
  n,d, starts:Array.from({length:60},(_,i)=>i).filter(i=>Math.floor(i/d)%n===0)
}));
let best=K, tests=0;
function check(){
  tests++;
  let raw=0;
  for(let j=0;j<60;j++){raw+=Math.abs(A[j]);if(raw>best)return;C[j]=0;}
  let sum=0;
  for(const {n,d,starts} of axes){
    sum=0;
    for(const s of starts){
      let a=0;
      for(let k=0,j=s;k<n;k++,j+=d){
        const z=a+A[j];
        C[j]=Math.max(C[j],Math.abs(a)+Math.abs(z));
        a=z; sum+=C[j]; if(sum>best)return;
      }
    }
  }
  if(sum%4!==2)return;
  if(sum<best){best=sum;winners.length=0;}
  winners.push([...U]);
}
function go(i,started){
  if(i===B.length){if(started)check();return;}
  const {w,s}=B[i], L=Math.floor(K/(8*w));
  for(let a=started?-L:0;a<=L;a++){
    U[i]=a;
    if(a)for(const [j,c] of s)A[j]+=a*c;
    go(i+1,started||a!==0);
    if(a)for(const [j,c] of s)A[j]-=a*c;
  }
}
go(0,false);
if(best!==90 || tests!==1793137 ||
   JSON.stringify(winners)!=="[[4,1,1,0,1,0,0,0,0]]")throw Error("replay");
~~~

The prefix bound is a reusable certificate: all orthants are forced to carry the same absolute signed mass, so a potentially large high-dimensional search shrinks before the cost test. Independent axis totals are still insufficient; the winning array exhibits that loss directly.
