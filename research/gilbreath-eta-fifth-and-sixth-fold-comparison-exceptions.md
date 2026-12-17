# The fifth and sixth eta folds: one failure, then four

Continue the independent [Erdős sign census](https://github.com/eliottcassidy2000/math/blob/bd768d68efc8aff6566248a34d38f3b6eff070f4/research/gilbreath-eta-square-second-third-row-order-exact-64-bit.md) and [Gauss's tie classification](https://github.com/eliottcassidy2000/math/blob/c277afed5e483313ab836a8f6f71e73730ad59b7/research/gilbreath-eta-third-sign-rigidity-and-two-fourth-fold-exceptions.md). At fold t we compare the two depth-(t−1) parents from t+1 consecutive primes, all above 3 and below 2⁶⁴. Complete list when an original strict signed comparison changes under E(p)=(p²−1)/24:
```
fold  primes                           signed difference before → after
5     13,17,19,23,29,31                     2 → 0
6     11,13,17,19,23,29,31                  2 → −1
6     13,17,19,23,29,31,37                 −2 → 2
6     41,43,47,53,59,61,67                  2 → 0
6     47,53,59,61,67,71,73                 −2 → 0
```

In a cone of span R and endpoint sum H with maximum gap G, let W be the sum of the two largest entries of Pascal row t−2. The [shared endpoint curvature bound](https://github.com/eliottcassidy2000/math/blob/71bea0b8785305b07ba84812db43db627c803293/research/gilbreath-eta-square-pascal-disjoint-mass-decoder.md) uses the same H on both depth-(t−1) parents, so error in their comparison in 24-scaled units is ≤ W R²/2 against the main term of magnitude ≥2H. Since R≤tG and H≥2P for first prime P, it suffices that P > W t² G²/8. Here W is 6 and 10 respectively. The [published exhaustive gap bound](https://primegap-list-project.github.io/fully-analyzed/) G=1550 supplies the first cutoff. Every cone below that cutoff is contained below 108,121,820, where the first sieve below proves a maximum gap of 220. This shrinks the largest cutoff to 2,178,000. The second sieve keeps rolling signed comparisons, never computing squares from primes near the 64-bit boundary. All recorded eta differences in the replay are multiplied by 24.

```js
{
const G=1550,Tmax=45*G*G,N=Tmax+6*G+20;
let a=new Uint8Array((N>>1)+1),prev=3,g=0,witness=[];
for(let p=3;p<=N;p+=2)if(!a[p>>1]){
 if(p*p<=N)for(let k=p*p;k<=N;k+=2*p)a[k>>1]=1;
 if(p-prev>g){g=p-prev;witness=[prev,p];}prev=p;
}
console.log({N,g,witness});
if(g!==220)throw Error("gap cap");
}
{
const cap=220,T=Math.ceil(10*36*cap*cap/8),N=T+6*cap+20;
const M=new Uint8Array(N+1);let A=[],B=[],p0=0,tape=[],bad={5:[],6:[]},tested={5:0,6:0};
for(let p=2;p<=N;p++)if(!M[p]){
 if(p*p<=N)for(let k=p*p;k<=N;k+=p)M[k]=1;
 if(p<5)continue;
 if(p0){A[0]=(p-p0);B[0]=(p-p0)*(p+p0);}
 tape.push(p);if(tape.length>7)tape.shift();p0=p;
 let a=A[0],b=B[0];
 for(let i=1;i<=5&&i<tape.length-1;i++){
  let x=a-A[i],y=b-B[i]; A[i]=a;B[i]=b;a=Math.abs(x);b=Math.abs(y);
  const t=i+1;if(t<5)continue;
  const window=tape.slice(-t-1), lim=t===5?6*25*cap*cap/8:T;
  if(window[0]<=lim){tested[t]++;if(x&&Math.sign(x)!==Math.sign(y))bad[t].push([window,x,y]);}
 }
 A[Math.min(6,tape.length-1)]=a;B[Math.min(6,tape.length-1)]=b;
}
console.log({T,N,tested,bad});
if(tested[5]!==71825 || tested[6]!==161186 || JSON.stringify(bad)!=='{"5":[[[13,17,19,23,29,31],2,0]],"6":[[[11,13,17,19,23,29,31],2,-24],[[13,17,19,23,29,31,37],-2,48],[[41,43,47,53,59,61,67],2,0],[[47,53,59,61,67,71,73],-2,0]]}')throw Error("comparison census");
}
```
This verifies finite-range changes in order. It makes no claim about the leading wall.
