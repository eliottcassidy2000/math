# At 27 wraps the exceptional pentagon closes over the rationals, not on the actual rail

The [relaxed affine and raw-parity census](https://github.com/eliottcassidy2000/math/blob/8e771d6ca0ccc5d711b327aa54bc7f212651f3bb/research/collatz-five-cycle-raw-exceptional-veto-at-27.md) already rules out a calibrated raw pentagon through cap 30. Here is a stronger intermediate obstruction at the first cap with several exceptional moves: **no exceptional pentagon at cap 27 has a common integral root on either fixed-gap progression**, before testing isolation, raw parities, or product factorization. So any actual cap-27 five-cycle at sufficiently large orders is entirely centered. This does not supersede the stronger cap-30 raw-calibration bound.

## Keep the affine closure and the root congruence together

Write \(m_i\equiv r\bmod1536\), with \(r=297,1227\). If the \(a\)-wrap strip on the lower order \(m_i\) and the \(b\)-wrap strip on the larger \(m_j\) overlap, then \(a>b\),
\[
 -12a<D:=a m_i-b m_j<12b,\qquad D\equiv (a-b)r\bmod1536,\qquad \gcd(a,b)\mid D.
\]
Use \(z_i=(5m_i+\sigma)/1536\), with \(\sigma=51\) or 9. Each directed edge is
\[
 z_j=(a z_i-c)/b,\quad c=\bigl(5D+(a-b)\sigma\bigr)/1536,
\]
or its inverse. The rail requires \(z_i\equiv1\bmod5\) on plus and \(z_i\equiv4\bmod5\) on minus. At cap 27 the exact exceptional wrap pairs, *including unreduced pairs*, are \((26,25),(27,26),(27,21)\); for each \(c=+1\) on plus and \(-1\) on minus. Other allowed pairs have \(c=0\).

With leading labels \(\rho_i\) normalized by the least, the normalized drift around an exceptional edge is \(\pm1/\theta\) for \(\theta=a\rho_i=b\rho_j\). Every exceptional \(\theta\) is in \([26,28]\). Any unequal count of signs among at most five drifts fails to cancel (even three smallest magnitudes exceed two largest). Hence an exceptional pentagon must have two or four such edges. For fixed signature, a nonidentity affine composite can close at at most one root and is irrelevant sufficiently far out. Leading labels must be distinct: two equal ones would give table orders at distance below \(2\cdot12\cdot28<1536\), from the normalized overlaps along their at-most-two-edge connecting path. Thus they cannot be distinct orders in the same progression.

Rotate to an exceptional first edge. Enumerate its four successive affine states (including the start and before closure), and require the fifth map to equal the inverse of the composite of the first four. For affine state \(z_i=(A_i z_0+C_i)/B_i\), write \(z_0=z_*+5k\), where \(z_*=1\) or 4. The residual condition is
\[
 A_i k\equiv \frac{z_*(B_i-A_i)-C_i}{5}\pmod {B_i}.
\]
A noninteger right side is impossible. The remaining linear congruences require divisibility by the corresponding gcd, then pairwise compatibility of their reduced moduli. This is an exact check of one shared integer parameter, not separate choices of root for the five edges.

## Replay

The counts on **each** rail are 106 oriented moves, 4,208 closed exceptional words with distinct leading labels (with an exceptional edge marked first), 272 after enforcing the normalized cap, and **zero** after the shared integer congruences.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const reduce=(a,b,c)=>{const g=gcd(gcd(a,b),c);return [a/g,b/g,c/g];};
const mod=(a,b)=>(a%b+b)%b;
function test(r){
 const W=27,sig=r===297?51:9,Q=[],base=r===297?1:4;
 for(let a=2;a<=W;a++)for(let b=1;b<a;b++){
  const h=mod((a-b)*r,1536);
  for(const D of [h,h-1536])if(D>-12*a&&D<12*b&&D%gcd(a,b)===0){
   const e=(5*D+sig*(a-b))/1536;
   Q.push([a,b,-e],[b,a,e]);
  }
 }
 const key=([a,b,c])=>reduce(a,b,c).join(),db=new Map();
 for(const q of Q){const x=key(q);if(!db.has(x))db.set(x,[]);db.get(x).push(q);}
 const p=[[1,1,0]],route=[],out=[0,0,0];
 function inv(x,m){let a=x,b=m,u=1,v=0;while(b){const k=Math.floor(a/b);
   [a,b]=[b,a-k*b];[u,v]=[v,u-k*v];}return mod(u,m);}
 function crt(){
  const c=[];
  for(const [u,v,t] of p){
   const h=(base*(v-u)-t)/5,g=gcd(u,v);
   if(!Number.isInteger(h)||h%g)return false;
   const b=v/g,a=mod(h/g*inv(mod(u/g,b),b),b);
   if(c.some(([l,k])=>(k-a)%gcd(b,l)))return false;
   c.push([b,a]);
  }
  return true;
 }
 function go(d,e){
  const [a,b,c]=p.at(-1);
  if(d===4){
   for(const q of db.get(key([b,a,-c]))||[]){
    const ne=e+ +(q[2]!==0);if(ne!==2&&ne!==4)continue;
    out[0]++;
    const root=p.reduce((x,y)=>x[0]*y[1]<=y[0]*x[1]?x:y);
    if([...route,q].some((z,i)=>z[0]*p[i][0]*root[1]>28*root[0]*p[i][1]))continue;
    out[1]++;if(crt())out[2]++;
   }
   return;
  }
  for(const q of Q){
   const [u,v,h]=q,x=reduce(u*a,v*b,u*c+h*b),ne=e+ +(h!==0);
   if(ne>4||p.some(y=>x[0]*y[1]===y[0]*x[1]))continue;
   p.push(x);route.push(q);go(d+1,ne);route.pop();p.pop();
  }
 }
 for(const q of Q)if(q[2]){p.push(reduce(...q));route.push(q);go(1,1);route.pop();p.pop();}
 return [Q.length,...out];
}
for(const r of [297,1227])if(test(r).join()!=="106,4208,272,0")throw Error(r);
~~~

The raw-binary question has a stricter target than cycle closure. Here the exceptional rational configurations fail one layer earlier, because their offsets do not land on a common integral chart.
