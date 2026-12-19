# Long uniform returns have a rational generating function and tribonacci growth

[Euler's singleton-versus-long run compression](https://github.com/eliottcassidy2000/math/blob/14d23a86c44c78411864262a31869f02bfd31195/research/euler-chan-pak-return-run-exact-composition-compression.md) gives an exact sum over marked compositions for the uniform two-orbit return T_s. The compressed paths in fact have **at most one unrestricted return segment**, which collapses the entire sum to a rational function. In particular, with s the number of interior return vertices,
```
H(T_s)=2H(T_(s−1))−H(T_(s−4))     for every s≥6.
```
The dominant growth factor is the tribonacci root of x³=x²+x+1 (about 1.8393). This is an exact count within the uniform-return family, not a coverage theorem.

## Why there is only one free segment

Use maximal A-blocks, B-blocks and consecutive **return segments** in the traversal; a return segment may contain several of Euler's original increasing runs. The run labels inside a segment are strictly decreasing in original position. Following B can enter only run 1, hence such a segment must be this single original run. Exiting a segment into A requires ending at run k, hence that segment must likewise be a single original run.

If the orbit order ever has B before a later A, at its transition the intervening return segment must be B→return→A. Its largest label must be 1 and smallest must be k, so k=1 and it contains the entire return. This is precisely the intact-return case. Otherwise all A-blocks precede all B-blocks. Then:
* a return segment before the first A or between two A-blocks must consist solely of original run k. At most one is possible;
* a return segment between two B-blocks or after the last B must consist solely of original run 1. At most one is possible;
* the sole remaining possible return segment is between the last A and first B. It holds all remaining original runs, in decreasing order.

Thus neither orbit uses over two blocks. The unconstrained central segment cannot have two adjacent short runs, by Euler's rule; one of its ends is forced long exactly when no outer slot has taken that end's original run. These are all the restrictions, since the three segments are separated by orbit blocks in the full path.

## Rational extraction

Let u_A,u_B be the single-run weights (175 or 189), and v_A,v_B the two-run weights (both 1638 here). Put x=z, y=z²/(1−z), and
```
L_A=u_A x+(u_A+v_A)y,     L_B=u_B x+(u_B+v_B)y,     D=1−y(1+x).
```
The optional extreme slots have weight L_A and L_B: with a short run it must be outside the orbit, and with a long run it can also split that orbit into two blocks. For the middle slot, nonempty strings with no adjacent shorts and both endpoints forced long have weight y/D. For one endpoint forced long the weight is y(1+x)/D; for no forced ends the weight is (1+x)/D−1. Include paths with no middle slot and the intact-return case, to get
```
Σ_(s≥1) H(T_s) z^s =
 (u_A+v_A)(u_B+v_B) z/(1−z)
 + [u_A u_B y + u_B L_A + u_A L_B + (1+x)L_A L_B]/D.
```
The denominator is (1−z)(1−z−z²−z³)=1−2z+z⁴. With P=u_Au_B, Q=u_Av_B+v_Au_B, R=v_Av_B, S=P+Q+R, the numerator is
```
(S+2P)z + (Q−S)z² − Sz³ − Pz⁴ + Rz⁵.
```
This proves the stated recurrence. Moreover the rational denominator has a simple positive dominant zero at the reciprocal tribonacci root, and the positive-term generating expression has a nonzero pole there (already its u_Au_B y/D contribution does). The other poles are larger in modulus by strict triangle inequality for the consecutive exponents 1,2,3. Thus H(T_s) is asymptotic to a positive constant times the tribonacci root to the s-th power, for each choice of module types.

Independent replay compares all four pairs of types through s=10 against the underlying subset/run-weight dynamic program:
```js
const r=(function(){
function bound(q,type=[0,0]){
 const W=[[0,175,1638,6678,15120,20160,15120,5040],[0,189,1638,6678,15120,20160,15120,5040]],n=q.length,sm=(1<<(n-2))-1,dp=new Float64Array(64*(sm+1)*n),v=(a,b,m,i)=>(((a*8+b)*(sm+1)+m)*n+i);
 for(let i=0;i<n;i++)dp[v(i===0?1:0,i===1?1:0,i>=2?1<<(i-2):0,i)]=1;
 let H=0;
 for(let a=0;a<=7;a++)for(let b=0;b<=7;b++)for(let m=0;m<=sm;m++)for(let i=0;i<n;i++){
  const z=dp[v(a,b,m,i)];if(!z)continue;if(a>0&&b>0&&m===sm)H+=z*W[type[0]][a]*W[type[1]][b];
  for(let j=0;j<n;j++)if(q[i]>>j&1){
   if(j===0&&a<7)dp[v(a+1,b,m,j)]+=z;
   if(j===1&&b<7)dp[v(a,b+1,m,j)]+=z;
   if(j>=2&&!(m>>(j-2)&1))dp[v(a,b,m|1<<(j-2),j)]+=z;
  }
 }
 return H;
}
const strong=q=>q.every((_,i)=>{let S=1<<i;for(let k=0;k<q.length;k++)for(let j=0;j<q.length;j++)if(S>>j&1)S|=q[j];return S===(1<<q.length)-1;});



function base(s){const q=Array(s+2).fill(0);q[0]=2;q[1]=4;for(let i=0;i<s;i++){const a=i+2;if(i<s-1)q[0]|=1<<a;else q[a]|=1;if(i>0)q[a]|=2;if(i+1<s)q[a]|=1<<(a+1);for(let j=0;j<i-1;j++)q[a]|=1<<(j+2);}return q;}
let checks=0,first=[];
for(const t of [[0,0],[0,1],[1,0],[1,1]]){
 const U=[175,189][t[0]],V=[175,189][t[1]],P=U*V,Q=(U+V)*1638,R=1638**2,S=P+Q+R;
 const N=[0,S+2*P,Q-S,-S,-P,R],ans=[0];
 for(let n=1;n<=10;n++){
  const z=(N[n]??0)+2*ans[n-1]-(ans[n-4]??0);
  if(z!==bound(base(n),t))throw Error("return "+[n,...t,z,bound(base(n),t)]);
  ans.push(z);checks++;
 } first.push(ans.slice(1));
}
return {checks,first};
})();
if(r.checks!==40)throw Error("checks");
```

For interval shores the first six counts are 3348219, 3982769, 4678569, 9326513, 17987851, 31992933. The formula preserves the divisibility forced by the independent 7-rotations; it does not turn this uniform family into a prime lane construction.
