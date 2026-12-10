# A fixed quadratic GRH sign using only primes below 5.2X

This is a sharp numerical tightening, for the real primitive character modulo 5, of [Gauss's unequal dilation packet](https://github.com/eliottcassidy2000/math/commit/b8a9cc1993d9c1a38db72d0eb4cf7f9add781676), [Shannon's rational test](https://github.com/eliottcassidy2000/math/commit/7f115e9c0dd679ebbe6211ee78628c643521174d), and the [earlier radius 256/49 test](grh_conductor_five_fixed_unequal_dilation_window_256_49_20261210.md). It does not prove the prime inequality, and there is no minimum-width claim.

Take the positive rational-square dilation bases
`a₀=(7143/5000)², a₁=(1319/1000)², a₂=(121/100)².`
For F(X)=Σ_(p>X) χ₅(p)p^(-2)(1−X/p)² and D_aF(X)=F(aX), GRH for this fixed character is equivalent to eventual nonpositivity of
`(1−D_(a₀))(1−a₁^(-1)D_(a₁))(1−a₂^(-2)D_(a₂)) F(X)`
at all sufficiently large integers. It uses only primes between X and a₀a₁a₂X, where a₀a₁a₂≈5.198542793<5.2. As before the three factors kill exactly the three polynomial tail degrees; the Mellin factors are nonzero in the detection strip and the fixed-character real-axis exclusion stays unchanged.

The exact normalized budget is <0.4998 against prime-square bias 0.5. Its two certified contributions are <0.476978 from the first 24 positive ordinates with their negatives, and <0.022821 from the rest. The extra improvement over the earlier replay is retaining the certified inverse-cube tail bound <0.0002973 rather than rounding it to 0.0003. Use in the earlier partial-summation formula log55<4.00734, 1/π<0.31831. The logarithm is checked here using log(55/32)+5log2 with positive atanh series; the pi inequality follows from π>3.1415926. The code checks the rest by exact scaled integer operations. Consequently a positive asymptotic margin remains, though much smaller than for the radius-8 criterion. The choice can be used as a fixed arithmetic target but is not evidence of an unconditional sign.

```js
const S=10n**24n,D=1000n;
const g=[6648,9831,11958,16033,17566,19540,22227,24588,26776,28461,29707,33000,34728,35868,38129,39560,41842,44031,45427,46492,48345,51087,52125,53830].map(BigInt);
const ps=[[7143n,5000n],[1319n,1000n],[121n,100n]];
const add=([a,b],[c,d])=>[a*d+c*b,b*d],mul=([a,b],[c,d])=>[a*c,b*d];
const div=([a,b],[c,d])=>[a*d,b*c],sub=([a,b],[c,d])=>[a*d-b*c,b*d],up=(n,d)=>(n+d-1n)/d;
const sq=x=>mul(x,x),one=[1n,1n];
const ds=ps.map(([p,q],j)=>[q**BigInt(3+2*j),p**BigInt(3+2*j)]);
const hh=ps.map(([p,q])=>{
 const u=p-q,v=p+q;let s=0n;
 for(let j=1n;j<=45n;j+=2n)s+=4n*S*u**j/(j*v**j);
 const tail=up(4n*S*u**47n,47n*v**45n*(v*v-u*u));
 return [s,s+23n+tail];
});
function cosLower(x,range){
 let ans=0n,fac=1n;
 for(let j=0;j<=100;j++){
   if(j)fac*=BigInt((2*j-1)*(2*j));
   const k=BigInt(2*j),a=S*x**k/(fac*S**k);
   ans+=j%2?-a:a;
 }
 fac*=201n*202n;
 const lb=ans-101n-up(S*x**202n,fac*S**202n)-range;
 return lb< -S? -S:lb;
}
function sqrtUp([a,b]){
 let l=0n,h=4n*S;if(h*h*b<a*S*S)throw Error('too high');
 while(h-l>1n){const m=(l+h)/2n;if(m*m*b<a*S*S)l=m;else h=m;}
 return h;
}
let finite=0n;
for(const t of g){
 let v=sq([105n,4n]);
 for(const m of [3n,5n,7n])v=div(v,[4n*t*t+m*m*D*D,4n*D*D]);
 for(let j=0;j<3;j++){
   const [lo,hi]=hh[j],x=lo*t/D,y=up(hi*(t+1n),D),c=[cosLower(x,y-x),S],d=ds[j];
   v=mul(v,div(sub(add(one,sq(d)),mul([2n,1n],mul(d,c))),sq(sub(one,d))));
 }
 finite+=sqrtUp(v);
}

function logUp(p,q){
 const u=p-q,v=p+q;let s=0n;
 for(let j=1n;j<=45n;j+=2n)s+=up(2n*S*u**j,j*v**j);
 return s+up(2n*S*u**47n,47n*v**45n*(v*v-u*u));
}
if((logUp(55n,32n)+5n*logUp(2n,1n))*100000n>=400734n*S)
 throw Error('log55 bound');
if(31415926n*31831n<=10000000n*100000n)throw Error('pi bound');
const T=55n,log=[400734n,100000n],piinv=[31831n,100000n];
const t1=mul(mul([3n,2n*T*T],piinv),sub(log,[1n,2n]));
const t2=mul([1n,T**3n],sub(mul([123n,100n],add(log,[1n,3n])),[48n,1n]));
const tail3=add(t1,t2);
if(tail3[0]*10000000n>=2973n*tail3[1])throw Error('inverse cube tail');
const [ap,aq]=ps.reduce(([a,b],[p,q])=>[a*p,b*q],[1n,1n]);
if(5n*ap*ap>=26n*aq*aq)throw Error('span');
let tail=mul([105n,8n],[2973n,10000000n]);
for(const d of ds)tail=mul(tail,div(add(one,d),sub(one,d)));
const total=finite+up(tail[0]*S,tail[1]);
if(total*10000n>=4998n*S)throw Error('budget');
console.log({finite:String(finite),tail:String(up(tail[0]*S,tail[1])),total:String(total),scale:String(S)});
```
