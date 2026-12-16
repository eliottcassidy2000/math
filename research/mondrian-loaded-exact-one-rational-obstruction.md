# The loaded Mondrian clause rejects rational heights, not just one grid

For the [loaded weighted exact-one clause](https://github.com/eliottcassidy2000/math/blob/35b9d361d3521a80a77d177a85dcc1a1dbf32717/research/mondrian-loaded-weighted-exact-one-clause.md), the earlier proof excluded false Boolean assignments on the displayed integer grid. The stronger statement is that **none of the three false assignments can have rational internal heights at all**. Consequently no rational fine-grid refinement or rational affine rescaling can make those cases integral.

Keep the previous axes and port normalizations. If the Boolean sum is s, write K(u)=2/(49-u)−B(u), where B is the normalized weighted adder balance from the source. At a valid positive solution of the two-node system, K(u)=1/(u−x)>0, so if K=N/D, then x−27=(u−27)−D/N. The clause equation in X=x−27 is
[
  3X^2-2(u-11)X+16(u-27)=0.
]
Substituting expresses every solution's u as a zero of an integer polynomial whose primitive coefficients the replay constructs. For s=0,2,3, the respective degrees are 12,14,12. For s=0 reduce modulo 41; for s=2 and 3 reduce modulo 31. In each case the leading coefficient is a unit and there is no affine root. A rational root written in lowest terms would give a projective root modulo that prime; the leading-coefficient check rules out a root at infinity. Hence the false settings have no rational solution. The true setting still gives u=37,x=31 with the exact load cancellation. The argument requires no irrationality approximation or conjecture about the high-degree seam equation.

~~~js

const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+(b[i]??0n));
const mul=(a,b)=>{const c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c;};
const sc=(a,b)=>a.map(x=>x*b),gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const mod=(x,p)=>(x%p+p)%p;
function poly(s){
 const A=new Map(); const b=(q,w)=>A.set(q,(A.get(q)??0n)+BigInt(w));
 for(let j=0;j<3;j++){const v=j<s?20:0;b(v,-222);b(v+56,-222);}
 b(26,-264);b(50,-264);b(20,-50);b(56,-50);b(49,-2);
 const ps=[...A.keys()];const D=ps.reduce((r,q)=>mul(r,[-BigInt(q),1n]),[1n]);
 const N=ps.reduce((r,q)=>add(r,sc(ps.filter(x=>x!==q).reduce((v,y)=>mul(v,[-BigInt(y),1n]),[1n]),A.get(q))),[0n]);
 const X=add(mul([-27n,1n],N),sc(D,-1n));
 let P=add(add(sc(mul(X,X),3n),sc(mul([-11n,1n],mul(N,X)),-2n)),sc(mul([-27n,1n],mul(N,N)),16n));
 const d=P.reduce(gcd,0n);P=P.map(a=>a/d);while(P.at(-1)===0n)P.pop();
 return P;
}
const prime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
const val=(P,x,p)=>P.reduceRight((a,b)=>mod(a*x+b,p),0n);
const res=[0,1,2,3].map(s=>{const P=poly(s);let reject=[];
  for(let p=2;p<=1000;p++)if(prime(p)){let q=BigInt(p);if(P.at(-1)%q!==0n&&Array.from({length:p},(_,i)=>i).every(i=>val(P,BigInt(i),q)!==0n))reject.push(p);if(reject.length>=3)break;}
 return {s,deg:P.length-1,reject,coeff:P.map(String)};
});

for(const [s,d,p] of [[0,12,41n],[2,14,31n],[3,12,31n]]){
 const a=poly(s);
 if(a.length!==d+1||a.at(-1)%p===0n)throw Error('leading coefficient');
 for(let x=0n;x<p;x++)if(val(a,x,p)===0n)throw Error('projective residue veto');
}
if(val(poly(1),37n,1009n)!==0n)throw Error('accepted setting');
~~~

The remaining architecture still has external bit ports and weighted edges; preserving the equal-area noncongruence and supplying consistent copies through an entire plane seam network are separate tests.
