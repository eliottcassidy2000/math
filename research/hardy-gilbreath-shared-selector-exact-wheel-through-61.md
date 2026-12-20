# The forced primorial gives the exact local span through 61 shared selectors

The [Heraclitus bound](https://github.com/eliottcassidy2000/math/blob/4c411312994ba681200e6ec8447287adec8bffa3/research/heraclitus-gilbreath-many-shared-selectors-primorial-span.md) and [Lagrange bound](https://github.com/eliottcassidy2000/math/blob/8fc9057563be5177093c60a4a9b086e9501a3996/research/lagrange-gilbreath-shared-switch-optimal-wheel-exponent.md) give the exact exponent, and the first source checks exact local span through six selectors. The forced multiplier P_r itself suffices for **every 2≤r≤61**. This proves the exact minimum locally admissible span (3r+1)P_r for those r, with no extra index factor. The certificate uses just one even displacement d shared by all selectors. It is not an all-r statement or a prime-realization claim.

The list below is indexed by r−2. Each d was found by the residue matching test and independently certified by a component count for every prime ≤3r+2, totaling 1,472 checks. Larger primes cannot be covered by a single mask since it has only 3r+2 sites. In each prime check, take unhit anchor residues as vertices. A selector with two unhit endpoints adds an edge; one unhit endpoint gives a stub. The condition is that *some component* has fewer usable edges than vertices. Such a component cannot be hit by any mask. Conversely a connected component with enough edges has a stub or cycle, which can be oriented to hit each vertex, then its attached trees can be oriented away from the root. Thus the component check exactly certifies all masks without enumerating their number.

~~~js
const D=[4,4,8,8,10,10,4,4,26,26,80,80,4,4,28,28,80,80,64,64,128,128,80,80,1508,1508,748,748,176,176,2290,2290,566,566,6470,6470,344,344,2660,2660,2660,2660,3724,3724,1766,1766,7870,7870,15592,15592,16646,16646,4696,4696,23732,23732,19742,19742,19742,19742];
const primes=n=>Array.from({length:n-1},(_,i)=>i+2).filter(p=>{
 for(let j=2;j*j<=p;j++)if(p%j===0)return false;
 return true;
});
function blocked(r,m,d,p){
 const mm=Number(m%BigInt(p)), dd=d%p, mod=x=>(x%p+p)%p;
 const P=Array.from({length:p},(_,j)=>j),EA=[];
 const has=new Uint8Array(p);
 for(let j=0;j<=r;j++)has[3*j*mm%p]=has[(3*j+1)*mm%p]=1;
 function root(j){while(j!==P[j])j=P[j];return j;}
 for(let j=0;j<r;j++){
  const a=mod((3*j+2)*mm-dd),b=mod((3*j+2)*mm+dd);
  if(!has[a]&&!has[b]){P[root(a)]=root(b);EA.push(a);}
  else if(!has[a])EA.push(a);
  else if(!has[b])EA.push(b);
 }
 const V=new Int16Array(p),E=new Int16Array(p);
 for(let j=0;j<p;j++)if(!has[j])V[root(j)]++;
 for(const j of EA)E[root(j)]++;
 return V.some((v,i)=>v>E[i]);
}
let checks=0;
for(let r=2;r<=61;r++){
 const ps=primes(3*r+2),d=D[r-2];
 let m=2n;
 for(const p of ps)if(p>=5&&2*p<=3*r+(p%3===1?2:4))m*=BigInt(p);
 if(d<=0||BigInt(d)>=m)throw Error('displacement');
 for(const p of ps){if(!blocked(r,m,d,p))throw Error([r,p]);checks++;}
}
if(checks!==1472)throw Error(checks);
~~~

## Actual-prime check at the first unresolved size

For r=3 and m=10, I used a full Eratosthenes sieve through 50,000,100 and checked every possible start ≤50,000,000. Start 2 cannot work since the anchor at 12 is composite. There are eight starts with all eight prime anchors at offsets 0,10,30,40,60,70,90,100. None has exactly one additional prime in each open interval (10,30), (40,60), (70,90), at a noncentral position, and no additional prime anywhere else in the span. Thus **not even one actual three-selector window of span 100** is found in this range, for any positive displacements. This is consistent with the exact local wheel floor, which is not a realization theorem. It says nothing about larger starts, wider windows, or the unrestricted Gilbreath prime-2 wall.
