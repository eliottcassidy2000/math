# A smaller width-eight wheel witness, and an exact exclusion through ordinary gap 140

There is a strict width-eight unit-apex collision at half-span **421** before wheel tests, and at half-span **1095** with a jointly admissible union. The apices in both cases are **1 and 13** with four exact moments retained. The half-span 1095 improves the [earlier upper bound 1393 for a different seed](https://github.com/eliottcassidy2000/math/blob/c968de0acd698aeb4b2cf2e58a41ab4ee8acb696/research/gilbreath-width-eight-choudhry-sharp-pin-spans-487-1393.md). Neither span is claimed to be a global minimum.

Separately, an exhaustive search over all internal free-site shapes with each half-gap at most **70**, and all admissible pin dimensions within that gap cap, gives **no** full-tape four-moment collision with different apices, even allowing ties and ignoring prime wheels. Hence an actual such collision on odd consecutive primes must have at least one **ordinary gap 142 or larger**. This goes beyond the [previous inner-sign exclusion through half-gap 40](https://github.com/eliottcassidy2000/math/blob/d7c5bc0e304804d4e87f7c30b613dbebff2d21c1/research/gilbreath-width-seven-exact-collision-gap-caps.md).

## Two boards from one ideal seed

The five free sites relative to a shared origin are (4,5,66,76,105) and (0,10,61,81,104). Their first four powers sum equally, and the internal signs agree strictly. The unfiltered complete boards are
```
0,56,150,151,212,222,251,358,421
0,56,146,156,207,227,250,358,421
```
For the union-admissible case, dilate the free seed by three and repin around it:
```
0,156,446,449,632,662,749,1094,1095
0,156,434,464,617,677,746,1094,1095
```
The true common moment vector on these full boards is (5283,4219383,3768046005,3617199597987). Their doubled union has occupied counts (1,2,4,6,6,11) at primes (2,3,5,7,11,13). Primes above 13 cannot be saturated by the fourteen distinct points in the union. The dilation is necessary for this particular seed to be admissible at 3, since the free sites alone fill that wheel at coprime scales; this assertion is about the seed, not all possible quintets. The repinned final half-gap is one in both boards.

## Exhaustive gap-cap method

A normalized free quintet consists of zero and four cumulative sums of internal gaps from 1 through C. For the quintet x, set s=sum x and z_i=5x_i−s. Align the two means exactly: s mod 5 must agree and centered powers 2,3,4 must agree. The internal sign tape is also a necessary part of the key. Exact enumeration with C=70 leaves exactly **two** unordered inner matches, the displayed seed and its common reflection. Their common outer pin ranges are finite: adding a gap to the left or right of the free row requires the resulting gap on each board to be in [1,C]. The first and last half-gaps are shared and in [1,C]. Test the complete signs and apices within those ranges. No leaf works.

The code uses hashes only for location and compares the complete integer key. The powers are exact integers within JavaScript precision in the checked range. Early rejection never assumes a particular sign outside the internal free row. For each compatible pair the left additions and right additions are direct edge recurrences; they cover every integer pin arrangement. Joint or individual wheel checks are included but are not necessary for the cap-70 exclusion.

```js

function scan8(C){
 const K=C+1,n=K**4,big=1<<Math.ceil(Math.log2(C**4*1.5)),H=new Uint32Array(big),mask=big-1;
 let pairs=0,eligible=0;
 const cap=[C+1,C+1,C+1,C+1], count=[0,0,0,0], witness=[null,null,null,null], inner=[null,null];
 function key(p,q,r,s){
   const d=q-p,e=r-q,f=s-r,g=Math.abs(e)-Math.abs(d),h=Math.abs(f)-Math.abs(e),i=Math.abs(h)-Math.abs(g);
   const vals=[d,e,f,g,h,i];let sig=0,zeros=0;for(const x of vals){sig=3*sig+1+Math.sign(x);zeros+=!x;}
   const y=p+q,z=y+r,w=z+s,t=p+y+z+w,u=-t,v=5*p-t,x=5*y-t,bb=5*z-t,c=5*w-t;
   const a0=u*u,a1=v*v,a2=x*x,a3=bb*bb,a4=c*c;
   return [sig,t%5,a0+a1+a2+a3+a4,u*a0+v*a1+x*a2+bb*a3+c*a4,a0*a0+a1*a1+a2*a2+a3*a3+a4*a4,zeros,t];
 }
 function code(T){let h=0x1357ace;for(let j=0;j<5;j++){const a=T[j];h^=Math.imul((a|0)+0x9e3779b9,0x85ebca6b)^Math.imul(Math.floor(a/4294967296),0x9ce52991);h=Math.imul(h^(h>>>15),0xc2b2ae35);}return (h^(h>>>16))&mask;}
 function compare(a,b,v,w){let t=0;for(let j=0;j<a.length;j++){
  const q=v-a[j],r=w-b[j];if(Math.sign(q)!==Math.sign(r))return -1;if(!q)t++;v=Math.abs(q);w=Math.abs(r);
 }return t;}
 function edge(a,v){const s=[v];for(const x of a){v=Math.abs(v-x);s.push(v);}return s;}
 function row(a){let x=a.slice(),L=[],R=[];while(x.length){L.push(x[0]);R.push(x.at(-1));x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));}return [L,R];}
 function test(A,B,joint){for(const p of [3,5,7,11,13]){let z=0,y=0;for(const t of A)z|=1<<(t%p);for(const t of B)y|=1<<(t%p);if(joint?(z|y)===((1<<p)-1):z===((1<<p)-1)||y===((1<<p)-1))return false;}return true;}
 const decode=t=>[t%K,Math.floor(t/K)%K,Math.floor(t/K**2)%K,Math.floor(t/K**3)%K];
 for(let p=1;p<=C;p++)for(let q=1;q<=C;q++)for(let r=1;r<=C;r++)for(let s=1;s<=C;s++){
  const T=key(p,q,r,s);let j=code(T);
  for(;H[j];j=(j+1)&mask){
   const D=decode(H[j]),W=key(...D);if(W[0]!==T[0]||W[1]!==T[1]||W[2]!==T[2]||W[3]!==T[3]||W[4]!==T[4])continue;
   pairs++;if(!inner[0])inner[0]=[[p,q,r,s],D];if(!T[5]&&!inner[1])inner[1]=[[p,q,r,s],D];
   let x=[0,p,p+q,p+q+r,p+q+r+s], y=[0,D[0],D[0]+D[1],D[0]+D[1]+D[2],D[0]+D[1]+D[2]+D[3]];
   const U=x.map(t=>t+Math.max(0,(W[6]-T[6])/5)),V=y.map(t=>t+Math.max(0,(T[6]-W[6])/5)),L=Math.max(U[0],V[0]),R=Math.max(U[4],V[4]),Z=Math.min(U[4],V[4]);
   const base=Math.max(p,q,r,s,...D),B=Math.min(C,Math.max(...cap));if(base>B||L>=B||R-Z>=B)continue;
   const [Lp,Rp]=row([p,q,r,s]),[Lq,Rq]=row(D);
   for(let l=1;l+L<=B;l++){
    const al=l+U[0],bl=l+V[0],c1=compare(Lp,Lq,al,bl);if(c1<0)continue;
    const P=edge(Lp,al),Q=edge(Lq,bl);
    for(let f=1;f<=B;f++){
     const c2=compare(P,Q,f,f);if(c2<0)continue;
     const u=[...Rp,P.at(-1),edge(P,f).at(-1)],v=[...Rq,Q.at(-1),edge(Q,f).at(-1)];
     for(let rr=1;rr+R-Z<=B;rr++){
      const ar=rr+R-U[4],br=rr+R-V[4],c3=compare(u,v,ar,br);if(c3<0)continue;
      const F=edge(u,ar),G=edge(v,br);
      for(let h=1;h<=B;h++){
       const k=Math.max(base,al,bl,ar,br,f,h);
       const str0=T[5]+c1+c2+c3===0;
       if(k>cap[0]&&k>cap[1]&&(!str0||k>cap[2]&&k>cap[3]))continue;
       const c4=compare(F,G,h,h);if(c4<0)continue;
       const a=edge(F,h).at(-1),b=edge(G,h).at(-1);if(a===b)continue;
       const X=[0,f,...U.map(x=>x+f+l),f+l+R+rr,f+l+R+rr+h],Y=[0,f,...V.map(x=>x+f+l),f+l+R+rr,f+l+R+rr+h];eligible++;
       const strict=str0&&c4===0,poss=[true,test(X,Y,true),strict,strict&&test(X,Y,false)];
       for(let i=0;i<4;i++)if(poss[i]&&k<=cap[i]){
        if(k<cap[i]){cap[i]=k;count[i]=0;witness[i]=null;}
        count[i]++;if(!witness[i])witness[i]={X,Y,a,b,k};
       }
      }
     }
    }
   }
  }
  H[j]=p+K*q+K*K*r+K*K*K*s;
 }
 return {C,cap,count,witness,pairs,eligible,inner};
}
const q=scan8(70);
if(q.pairs!==2||q.eligible!==0||String(q.cap)!=="71,71,71,71")throw Error(JSON.stringify(q));
```

The size and width of the small witnesses concern integer templates. No claim of actual prime realization or of a leading-one result is made.
