# Reverse Pell atlas for short Type II double witnesses

This extends the [sharp universal count](https://github.com/eliottcassidy2000/math/blob/e1501f012abd1b258115955d2acef891b35a8944/research/erdos_straus_sharp_universal_short_type_ii_pell_descent_20261214.md) from multiplicity to the actual residue classes that can be double. For fixed numerator m≥4, only
`m^(−5/3) K^(1/3) + O_m(K^(1/5) log(2K))`
rows Y≤K have even one double class beyond the elementary family. For m=4 the first exceptional row is **1224**. These are possibility statements for short rows, not universal existence for a given p.

The input maps reduced primitive pairs to divisors u of Y² with u≡−pY mod D=mY−1. All collisions u<v have q=(v−u)/(gcd(u,v)D)=1. Write the coprime quotients as αs²,βt² with squarefree weights and Y=Hαβst. The cited descent fixes M=mH, reverses the sign of the constant at every shear/swap, and ends at zero. Its last positive state is forced: smaller weight and coordinate are 1, and the other coordinate is M. Relabel to keep the weight 1 on the s-coordinate, the other weight β on the t-coordinate. This includes the case β=1. Inverting an ordered descent step is unique: the former larger coordinate is the new smaller coordinate plus M times the other coordinate times its weight. Thus every original state occurs by reversing from (s,t)=(1,M). Conversely those inverse steps keep coprimality (each is a shear, adjusting a coordinate by a multiple of the product containing the other coordinate and its weight), and strictly exchange the larger term. Their signs alternate, so only the **odd-numbered positive states** solve the required difference = mY−1.

Write d=mH²β, X=md=βM² and t=Mw. Start at (s,w)=(1,1). After odd-indexed states update s←s+Xw; after even-indexed states update w←w+s. At every odd index j the row is Y=d·s·w and the pair of coprime quotients is {s², Xw²}. Each multiple d of m determines H,β uniquely by splitting d/m into square and squarefree parts. The common multiplier g can be **any divisor of d/m**, since Y²/(s²Xw²)=d/m. This gives actual colliding divisors of Y², and the associated prime class is p≡−mu mod mY−1, since mY≡1. For p>mK² the ordering inequality in the Type II reconstruction is automatic. Each class is a unit and is attainable by arbitrarily large primes, when prescribed at just that row.

At j=1 the row is d, so all ordinary collisions in a row Y divisible by m are {g,g mY} with g|Y/m. At j=3 the row is d(1+md)(2+md). At m=4,d=4 this yields row 1224 and the nonordinary pair {289,5184}, giving prime class 3739 mod 4895. To count the exceptional rows, j=3 is strictly increasing in d and contributes K^(1/3)/m^(5/3)+O_m(1). Each odd j≥5 has s·w≥X^(j−1) by the updates and therefore has at most O_m(K^(1/j)) choices of d. Also j=O(log K) since X≥16. The union contributes at most O_m(K^(1/5)log(2K)) beyond the cubic family, even with coincidences between different depths.

The replay compares the atlas to all pairs of congruent divisors over 225,000 rows; for m=4 the first two exceptional rows through 25,000 come from cubic seeds d=4 and d=8.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function divisorsSquared(y){
 let d=[1],n=y;for(let p=2;p*p<=n;p++)if(n%p===0){
  let e=0;while(n%p===0){n/=p;e++;}const base=d.slice();for(let i=1,z=p;i<=2*e;i++,z*=p)for(const x of base)d.push(x*z);
 }if(n>1){const base=d.slice();for(const x of base)d.push(x*n,x*n*n);}return d.sort((a,b)=>a-b);
}

let checked=0,exception=0,first;
for(let m=4;m<=12;m++){
 const B=Array.from({length:25001},()=>[]);
 for(let d=m;d<B.length;d+=m){
  let H=1,beta=d/m;for(let j=2;j*j<=beta;j++)while(beta%(j*j)===0){H*=j;beta/=j*j;}
  const X=m*d;
  let S=1,W=1;
  for(let j=1;d*S*W<B.length;j++){
   if(j%2){const a=S*S,b=X*W*W,Y=d*S*W;
    for(let g=1;g*g<=H*H*beta;g++)if(H*H*beta%g===0){
     B[Y].push([Math.min(a,b)*g,Math.max(a,b)*g]);let z=H*H*beta/g;if(z!==g)B[Y].push([Math.min(a,b)*z,Math.max(a,b)*z]);
    }
   }
   if(j%2)S+=X*W;else W+=S;
  }
 }
 for(let Y=1;Y<B.length;Y++){
  const D=m*Y-1,L=new Map(),got=[];
  for(const r of divisorsSquared(Y)){const j=r%D;if(L.has(j))got.push([L.get(j),r]);else L.set(j,r);}
  const norm=a=>a.map(x=>x.join(",")).sort().join(";");
  if(norm(got)!==norm(B[Y]))throw Error(JSON.stringify({m,Y,got,expect:B[Y]}));
  checked++;if(m===4&&got.some(([a,b])=>b!==m*Y*a)){exception++;if(!first)first={Y,got};}
 }
}
console.log({checked,exception,first});

```
