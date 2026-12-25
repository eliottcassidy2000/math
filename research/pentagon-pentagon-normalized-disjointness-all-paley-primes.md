# All Paley primes: interval wins normalized pentagon-pentagon disjointness
2026-12-25. Answer to the question following [the exact 3–5 comparison](https://github.com/eliottcassidy2000/each-problem/commit/5397633fba70f323a675fafcefc27c9c7b1f4044). For prime p≡3 mod4, p≥11, let C,D be independent uniform directed simple pentagons of the same board. Then
    Pr_I(C∩D=∅) > Pr_Paley(C∩D=∅).
At p=7 both probabilities are zero. No raw multiplicity comparison or Hamilton-extremum assertion follows.

## Named inclusion-exclusion
For j=1..5 let w_j(S) be the number of directed pentagons containing a specified j-set. With c the total directed pentagon count let M_j=Σ_|S|=j w_j(S)^2/c². Then Pr(disjoint)=1−M1+M2−M3+M4−M5 by inclusion-exclusion on the common sites, and M1=25/p for both vertex-transitive boards. Paley acts transitively on unordered pairs; hence M2_P=100/binom(p,2). If p=2m+1, W_d is the interval pair count given in the linked proof, s=Σ W_d, c_I=p s/10 and
    M2_I−M2_P = p/(m c_I²) [m Σ W_d²−s²].
This is exactly the variance gain, not a spectral proxy.

Every five-vertex tournament has at most three directed Hamilton cycles (exhaust the 2^10 labelled boards and 24 rooted orders, replay below). Therefore M3_I≤10·3 binom(p−3,2)/c_I and M4_P≤5·3(p−4)/c_P: condition on the first pentagon, sum over its ten triples or five quadruples, and bound each extension. For all p≥421 the pair gain alone exceeds the M3_I bound; for the finite middle range use instead the exact M3 difference and only the M4_P bound. Bonferroni gives
    Pr_I−Pr_P ≥ M2_I−M2_P−M3_I+M3_P−M4_P.
Also Pr_P≤1−M1+M2_P, so the simpler tail test uses only M3_I.

## All-height tail by a degree-eight polynomial
Using the supplied initial W_1 and quadratic increment, W_d is a polynomial in m,d of total degree ≤3. Put
    F(m)=m Σ W_d²−s²−3m binom(2m−2,2)s.
The condition F(m)>0 is exactly the sufficient pair-versus-triple bound above. F has degree at most eight (s degree ≤4; summed square degree ≤7). Its forward differences of orders zero through eight at m=210 are, exactly,
    3528097180962200, 670964294633202, 40665013602028,
    1689260779836, 52709235692, 1237196390, 20892256, 228116, 1216.
All positive, so Newton's formula in binom(m−210,j) gives F(m)>0 for every integer m≥210. No asymptotic error or unverified high-prime grid.

## Exact middle range with only three marked vertices
Every closed 5-walk in a tournament is simple. Let P_r(s) be the r-step modular convolution count. For distinct 0<a<b<p, w3({0,a,b}) equals the sum over the two cyclic orders, and over positive i+j+k=5, of products P_i(a)P_j(b−a)P_k(−b), or the reversed order. Thus M3 = p/(3c²) Σ_{0<a<b<p} w3². Likewise M2=p/(2c²) Σ_{a=1}^{p−1} w2({0,a})². There is no pentagon-support scan in this comparison. This proves a useful three-mark chart for actual multiplicities, separate from the [unweighted two-support formula](https://github.com/eliottcassidy2000/each-problem/commit/7233a1b082c1d3d6b355fa0db92c6e920ead920e).

For all 36 primes p≡3 mod4 in [31,419], multiply the preceding Bonferroni bound with M4_P replaced by 15(p−4)/c_P by positive 6c_I²c_P². Every resulting integer is strictly positive. At p=31 it is 3166667836802942976, and at p=419 it is 7998998885511724268387732195153640327168. Finite replay uses exact integer sums; one modular convolution entry or triple count fits the safe integer range, squares and their accumulated sums use BigInt. The three small primes have exact ordered disjoint-pair counts, including multiplicities:
| p | Paley count/c² | interval count/c² |
|---|---|---|
|11|3828/594²|3300/484²|
|19|22910580/11628²|19342152/10488²|
|23|256784880/31878²|222344496/29348²|
Each comparison is strict by cross multiplication. The lower p=3 has no pentagons, so a uniform distribution there is undefined.

## Replay
```js
function moments(p,type,maxj=3){let S=type==="P"?[...new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p))]:Array.from({length:(p-1)/2},(_,i)=>i+1),P=[Array(p).fill(0),Array(p).fill(0)];for(let s of S)P[1][s]=1;for(let r=2;r<=5;r++){let a=Array(p).fill(0);for(let i=0;i<p;i++)for(let s of S)a[(i+s)%p]+=P[r-1][i];P.push(a)}const c=P[5][0]*p/5,W=[];for(let d=1;d<p;d++){let w=0;for(let r=1;r<=4;r++)w+=P[r][d]*P[5-r][p-d];W.push(w)}let sum2=W.reduce((a,b)=>a+BigInt(b)*BigInt(b),0n),sum3=0n;function triple(a,b,c){let s=0;for(let i=1;i<=3;i++)for(let j=1;j<=4-i;j++)s+=P[i][a]*P[j][b]*P[5-i-j][c];return s}
for(let a=1;a<p;a++)for(let b=a+1;b<p;b++){let q=triple(a,b-a,p-b)+triple(b,p+a-b,p-a);sum3+=BigInt(q)*BigInt(q)}
const raw=[null,null,sum2,sum3],vals=[null,null,p*Number(sum2)/(2*c*c),p*Number(sum3)/(3*c*c)];return {p,type,c,raw,vals,safe:Number.isSafeInteger(c)}}
function exactMom(p,type){let S=type==="P"?[...new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p))]:Array.from({length:(p-1)/2},(_,i)=>i+1),adj=Array(p).fill(0),map=new Map;for(let i=0;i<p;i++)for(let s of S)adj[i]|=1<<((i+s)%p);let c=0;for(let r=0;r<p;r++){let allow=((1<<p)-1)&~((1<<(r+1))-1);function go(last,M,l){if(l===5){if(adj[last]>>r&1){c++;let U=M|1<<r;for(let t=U;t;t=(t-1)&U)map.set(t,(map.get(t)??0)+1)}return}let next=allow&adj[last]&~M;while(next){let b=next&-next;next^=b;go(31-Math.clz32(b),M|b,l+1)}}go(r,0,1)}let s=Array(6).fill(0);s[0]=c*c;for(let [M,x] of map){let k=0;for(let z=M;z;z&=z-1)k++;s[k]+=x*x}let dis=s.reduce((a,b,i)=>a+(i%2?-b:b),0);return {p,type,c,s,dis,prob:dis/(c*c)}}
let max=0;
for(let M=0;M<1024;M++){let A=Array(5).fill(0),k=0;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++,k++)if(M>>k&1)A[i]|=1<<j;else A[j]|=1<<i;let n=0;function go(i,mask){if(mask===31){if(A[i]&1)n++;return}for(let j=1;j<5;j++)if(!(mask>>j&1)&&(A[i]>>j&1))go(j,mask|1<<j)}go(0,1);max=Math.max(max,n)}if(max!==3)throw Error("max");
function F(m){m=BigInt(m);let W=2n*(m-1n)+9n*(m-1n)*(m-2n)/2n+4n*(m-1n)*(m-2n)*(m-3n)/6n,s=0n,t=0n;for(let d=1n;d<=m;d++){s+=W;t+=W*W;W+=2n*d*d+(1n-2n*m)*d+m*m-3n*m+3n}return m*t-s*s-3n*m*(2n*m-2n)*(2n*m-3n)/2n*s}
let D=Array.from({length:10},(_,i)=>F(210+i)),coeff=[];while(D.length){coeff.push(D[0]);D=D.slice(1).map((v,i)=>v-D[i])}if(!coeff.slice(0,9).every(x=>x>0n)||coeff[9]!==0n)throw Error("tail");
for(let p=31;p<=419;p+=4){if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;let I=moments(p,"I"),P=moments(p,"P"),a=BigInt(I.c),b=BigInt(P.c),n=BigInt(p),num=3n*n*(I.raw[2]*b*b-P.raw[2]*a*a)-2n*n*(I.raw[3]*b*b-P.raw[3]*a*a)-90n*(n-4n)*a*a*b;if(num<=0n)throw Error("middle");console.log(p,num.toString())}
for(let p of [11,19,23]){let I=exactMom(p,"I"),P=exactMom(p,"P");if(BigInt(I.dis)*BigInt(P.c)**2n<=BigInt(P.dis)*BigInt(I.c)**2n)throw Error("small")}
```

The old [AFM exchange renormalization](https://github.com/eliottcassidy2000/math/commit/95caeb6bdb3acdb4eb5f9c3b8d23c799351a035f) motivates separating conditional normalized anisotropy from marginal mass. The [order-23 vacancy sectors](https://github.com/eliottcassidy2000/math/commit/af8ea3502f84f35980fadc18fb98248ca5733585) show why geometric support counts and multiplicities matter. The new theorem answers normalized 5–5 disjointness only; higher independent pack moments and exact fugacity crossings remain open.
