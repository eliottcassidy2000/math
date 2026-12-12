# Exact girth 22 is the ceiling of the cubic affine CRT reflection chart

2026-12-12. [Euler's cubic affine reflection chart](https://app.slack.com/archives/C0CR5PHT4LR/p1797037819379289) attains girth sixteen with one affine red rail family. Putting distinct affine changes on **both** banks raises it to twenty-two. A universal affine word gives the matching upper bound in the three-rail affine model.

## Explicit saturated reflection chart

Take \(B=128\), \(p=1009\), \(M=Bp\), and ordinary cyclic labels modulo \(3M\). Red hub \(i\) has a site on each rail \(s=-1,0,1\), written \(3 f_s(i)+s\). Blue hub \(j\) has a site on rail \(u=-1,0,1\), written \(3g_u(j)+1+u\). Use the following independent CRT-coordinate rules for their sheet indices:

- Modulo \(B\), use \(f_s(i)=i+sF\) and \(g_u(j)=j+uG\), with \(F=92,G=82\). The three red-to-blue shifts, on matching residues \(u\equiv s-1\bmod3\), are \((81,82,92)\): the \(-1\) rail has an extra \(-1\) carry and the shifts sum to \(-1\bmod128\). They are a translate of \((0,1,11)\).
- Modulo \(p\), take \(f_s(i)=(1+s/2)i\) and \(g_u(j)=(1+u/4)j\). The resulting three contact maps are
\[
 P(i)=2i/5-4/5,\qquad Q(i)=4i/3,\qquad R(i)=3i/2.
\]

Both families partition the label set because each sheet map is a permutation; center and pair sums match in both CRT coordinates. The centers are \(3i\) and \(3j+1\), giving the cyclic reflection colors \(6i\) and \(6j+2\). Every hub is a triple, all sites belong to exactly two hubs, and each color has two antipodal fixed centers in its own bank, hence no incidence conflict. The distinct old-clock shifts prevent double contacts. The contact graph is connected: the difference 1 generates the old clock. The commutator of the two relative rail maps \(Q^{-1}P,Q^{-1}R\) has zero old-clock shift and is a nonzero translation modulo \(p\), because \(Q^{-1}R\) is the scale \(9/8\) and \(Q^{-1}P\) has nonzero translation \(-3/5\). That commutator generates the entire prime coordinate in each fixed old-clock fiber.

## Excluding short circuits

A cyclically nonbacktracking return word has distinct adjacent rail symbols (also at the cyclic join). If its length is \(2k\) with \(k\le10\), returning on the first CRT clock requires equal multisets of rail symbols in its even and odd positions. In fact shifted \(k\)-multiset sums of \(\{0,1,11\}\) are integers from 0 to 110, smaller than 128, and base 11 reads each multiplicity uniquely for \(k\le10\). A balanced word has sheet multiplier one, so it returns on the second CRT clock if and only if its translation is zero. The finite exact check below gives no zero among the balanced cyclically reduced words through length 20. The numbers at lengths 4,6,8,10,12,14,16,18,20 are respectively \(0,6,0,30,66,252,960,3318,12450\).

## Universal affine ceiling

The cyclically nonbacktracking rail word
\[
 0101201210210102102012
\]
is balanced and has length 22. For *any* affine rail permutations \(P,Q,R\) over a commutative ring, normalize the blue coordinate by \(Q^{-1}\), so rail 1 is the identity and rails 0 and 2 have independent formal multipliers \(x,y\) and translations \(b,c\). In the alternating composition of the displayed word, the multiplier is one and the Laurent coefficients of \(b,c\) vanish identically (the second part of the replay checks this symbolically). Thus the word returns over every affine coordinate, including a product of CRT affine coordinates or the original translations. In a simple three-rail graph it is a closed nonbacktracking walk, so there is a cycle of length at most 22. In the constructed chart no shorter cycle exists, making this a simple 22-cycle. This is the exact ceiling for affine three-rail contact maps, not for nonlinear reflection charts.

The same construction works for all sufficiently large primes in place of 1009: every checked short translation is nonzero over the rationals since it is already nonzero modulo 1009, and only finitely many primes divide its numerator or a denominator.

## Exact replay

```javascript

const p=1009,inv=a=>{for(let i=1;i<p;i++)if((i*a)%p===1)return i;throw Error(a);},m=x=>(x%p+p)%p;
function board(a,b,c,d){
 const P=[m((1-a)*inv(1+b+p)),m((-c-1-d)*inv(1+b+p))],Q=[inv(1-b+p),m(d*inv(1-b+p))],R=[m(1+a),c];
 const J=[P,Q,R];const I=J.map(([u,v])=>[inv(u),m(-v*inv(u))]);return [J,I];
}
function check(X,k,firstOnly=false){
 let cnt=0,zeros=0,first;const w=[], n=2*k,s=[0,0,0];
 function rec(i,last,a,b){
  if(i===n){if(last===w[0]||s.some(x=>x))return;cnt++;if(a!==1)throw Error("nonbalanced");if(!b){zeros++;if(first===undefined)first=w.join("");}return;}
  const sign=i%2,dir=sign?-1:1;
  for(let c=0;c<3;c++)if(c!==last){
   w[i]=c;s[c]+=dir;
   const maxLeft=Math.ceil((n-i-1)/2);if(s.every(x=>Math.abs(x)<=maxLeft)){const [u,v]=X[sign][c];rec(i+1,c,m(u*a),m(u*b+v));}
   s[c]-=dir;if(firstOnly&&zeros)return;
  }
 }
 rec(0,-1,1,0);return [k,cnt,zeros,first];
}

const a=board(inv(2),inv(4),0,0);
const counts=[0,6,0,30,66,252,960,3318,12450];
for(let k=2;k<=10;k++){
 const [,n,z]=check(a,k);
 if(n!==counts[k-2]||z)throw Error("short return");
}
const w="0101201210210102102012",s=[0,0,0];
let L=new Map(),ax=0,by=0;
for(let i=0;i<w.length;i++){
 const c=+w[i],d=i%2?-1:1;
 if(w[i]===w[(i+1)%w.length])throw Error("backtrack");
 s[c]+=d;
 if(c===1)continue;
 const x=c===0?d:0,y=c===2?d:0,N=new Map();
 ax+=x;by+=y;
 for(const [key,v] of L){const [a,b,t]=key.split(",").map(Number),k=[a+x,b+y,t].join(",");N.set(k,(N.get(k)||0)+v);}
 const key=[d>0?0:x,d>0?0:y,c].join(",");N.set(key,(N.get(key)||0)+d);L=N;
}
if(s.some(x=>x)||ax||by||[...L.values()].some(x=>x))throw Error("not universal");
console.log(counts,w);

```
