# Eliminate both outer inputs at any Gilbreath depth

[The three-row middle-pair rule](https://github.com/eliottcassidy2000/math/blob/b41ac28b6604ccb23245e0d550b6036bfe58c78f/research/gilbreath-three-row-exact-center-hull-and-growing-overlay.md) extends to **every depth d≥2**. Condition on the d−1 interior inputs. The two outer parity intervals can then be eliminated exactly, regardless of how wide they are. At depth four, a small middle-triple cap is enough for a practical extra overlay, just as the middle pair suffices at depth three.

Let `D` denote absolute adjacent differences. Fix the d−1 inner input values and compute their smaller triangle. Until the final gate, the two uncertain boundary traces are independent: each new boundary value is |z−c|, with c the adjacent fixed value in the inner triangle at that row. No gate before the apex sees both unknowns. The absolute image of a finite step-two progression under z↦|z−c| is another complete step-two progression, with minimum equal to the nearest distance and maximum the farthest. For completeness, the shifted signed progression is step two; reflecting its negative part and pairing the pieces cannot create a gap on their common parity progression. Iterate these exact progressions independently, then take the absolute distance between the two remaining progressions. This has exact lower and upper endpoints by the same nearest/farthest rule applied to their signed difference. Taking extrema over feasible tuples of inner values now gives the exact outer hull of the independent input boxes. Cost is O(d²) per interior tuple using its triangle, independent of the two outer widths.

This is a named boundary reduction, not a claim that independent boxes at different depths correspond to independent prime gaps. It avoids both the invalid all-corners rule and an exponential cost in the width of the two outer boxes. Correlated inputs beyond the box can only reduce the attainable set.

## Four-stride check at 9,973

The following addition to the three-row replay limits consideration to at most 24 different choices for the three middle inputs, and uses a fourth older right edge as needed. The 5,000 independent test boxes used random parity intervals with lower endpoints from 0 to 8 and strides of width at most nine; brute-force enumeration found exact agreement of both hull endpoints. At caps 64,96,128 the fourth overlay strictly tightens 94,82,66 evaluated cells respectively. At this budget it **does not** extend the certified horizons 2110,1733,1363. So more local precision helps some cells without necessarily buying another leading step. The implementation uses original prime-derived parity only for the continuation, not exact future heights.

```js
function fourth(l,h){
 let low=Infinity,high=0;
 for(let b=l[1];b<=h[1];b+=2)for(let c=l[2];c<=h[2];c+=2)for(let d=l[3];d<=h[3];d+=2){
  const e=Math.abs(b-c),f=Math.abs(c-d),g=Math.abs(e-f);
  let a=l[0],A=h[0],z=l[4],Z=h[4];
  for(const x of [b,e,g]){const q=gapAbs(a-x,A-x);A=Math.max(A-x,x-a);a=q;}
  for(const x of [d,f,g]){const q=gapAbs(z-x,Z-x);Z=Math.max(Z-x,x-z);z=q;}
  low=Math.min(low,gapAbs(a-Z,A-z));high=Math.max(high,A-z,Z-a);
 }return [low,high];
}
function primes(n){const S=new Uint8Array(n+1),P=[];for(let p=2;p<=n;p++)if(!S[p]){P.push(p);for(let j=p*p;j<=n;j+=p)S[j]=1;}return P;}
function diagonal(N){
 const P=primes(N).slice(1),A=new Uint16Array(P.length-1);let H=0;
 for(let j=1;j<P.length;j++){let x=(P[j]-P[j-1])/2;
  for(let i=0;i<j-1;i++){const z=A[i];A[i]=x;x=Math.abs(x-z);}A[j-1]=x;
  if(x>1)throw Error('apex');
 }return [P.at(-1),A];
}



function exactThird(al,ah,bl,bh,cl,ch,dl,dh){
 let low=Infinity,high=-Infinity;
 for(let b=bl;b<=bh;b+=2)for(let c=cl;c<=ch;c+=2){
  const v=Math.abs(b-c),u0=gapAbs(al-b,ah-b),u1=Math.max(ah-b,b-al),
        w0=gapAbs(dl-c,dh-c),w1=Math.max(dh-c,c-dl);
  const f0=gapAbs(u0-v,u1-v),f1=Math.max(u1-v,v-u0),g0=gapAbs(w0-v,w1-v),g1=Math.max(w1-v,v-w0);
  low=Math.min(low,gapAbs(f0-g1,f1-g0));high=Math.max(high,f1-g0,g1-f0);
 }
 return [low,high];
}
function gapAbs(l,u,m=2){if(l>0)return l;if(u<0)return -u;const r=((l%m)+m)%m;return Math.min(r,m-r);}
function diamond(al,ah,bl,bh,cl,ch){
 const low=Math.min(gapAbs(al-ch,ah-cl),gapAbs(al+cl-2*bh,ah+ch-2*bl,al===ah&&cl===ch?4:2));
 function at(b){return Math.max(Math.max(ah-b,b-al)-gapAbs(cl-b,ch-b),Math.max(ch-b,b-cl)-gapAbs(al-b,ah-b));}
 return [low,Math.max(at(bl),at(bh))];
}
function tripleGrow(A,par,cap,limit=48,lim4=32){
 const N=A.length+par.length,K=(N+31)>>5;
 let lo=new Uint32Array(N),hi=new Uint32Array(N),olo=new Uint32Array(N),ohi=new Uint32Array(N),nl=new Uint32Array(N),nh=new Uint32Array(N);
 let W=new Uint32Array(K),O=new Uint32Array(K),Q=new Uint32Array(K),F=new Uint32Array(K),flo=new Uint32Array(N),fhi=new Uint32Array(N),farHot=-1;lo.set(A);hi.set(A);let hot=-1,oldHot=-1;
 const msk=k=>k===32?-1:(1<<k)-1;
 for(let i=0;i<A.length;i++){if(A[i]&1)W[i>>>5]|=1<<(i&31);if(A[i]>1)hot=i;}
 const pre=x=>{x^=x<<1;x^=x<<2;x^=x<<4;x^=x<<8;x^=x<<16;return x;};
 const last=[];let fourthCount=0;let gains=0,visits=0,tries3=0,gains3=0;
 for(let t=0;t<par.length;t++){
  const L=A.length+t,want=par[t],H=typeof cap==="function"?cap(t):cap;let a=want?1:2,b=H-((H^want)&1);
  if(b<a||H>0xffffffff)throw Error("no legal feeds");
  let j=0,next=-1,uuu=0,vvv=0,u=0,v=0,uu=0,vv=0;
  for(;j<L&&(j<=hot||b>1);j++){
   const p=j>>>5,o=j&31,bit=(W[p]>>>o)&1,c=j<=hot?lo[j]:bit,d=j<=hot?hi[j]:bit,r=(a^c)&1;
   nl[j]=a;nh[j]=b;if(b>1)next=j;
   Q[p]=(Q[p]&~(1<<o))|((a&1)<<o);
   let m=Math.max(0,c-b,a-d),M=Math.max(b-c,d-a);
   a=m+((m^r)&1);b=M;
   if(t>0&&j>0){
    const k=j-1,e=(O[k>>>5]>>>(k&31))&1;
    const [l,h]=diamond(nl[k],nh[k],u,v,k<=oldHot?olo[k]:e,k<=oldHot?ohi[k]:e);
    if(l>a||h<b)gains++;a=Math.max(a,l);b=Math.min(b,h);if(a>b)throw Error("empty intersection");
   }
   if(t>1&&j>1&&b>1){
    const k=j-2,e=(O[k>>>5]>>>(k&31))&1,f=(F[k>>>5]>>>(k&31))&1;
    const A0=nl[k],A1=nh[k],B0=uu,B1=vv,C0=k<=oldHot?olo[k]:e,C1=k<=oldHot?ohi[k]:e,D0=k<=farHot?flo[k]:f,D1=k<=farHot?fhi[k]:f;
    if((1+(B1-B0)/2)*(1+(C1-C0)/2)<=limit){
     const [low,high]=exactThird(A0,A1,B0,B1,C0,C1,D0,D1);
     tries3++;if(low>a||high<b)gains3++;
     a=Math.max(a,low);b=Math.min(b,high);if(a>b)throw Error("empty triple");
    }
   }
   if(t>2&&j>2&&b>1&&lim4){
    const k=j-3,z=(O[k>>>5]>>>(k&31))&1,y=(F[k>>>5]>>>(k&31))&1,[So,Sl,Sh,shot]=last[0],x=(So[k>>>5]>>>(k&31))&1;
    const l=[nl[k],uuu,k<=oldHot?olo[k]:z,k<=farHot?flo[k]:y,k<=shot?Sl[k]:x];
    const h=[nh[k],vvv,k<=oldHot?ohi[k]:z,k<=farHot?fhi[k]:y,k<=shot?Sh[k]:x];
    if([1,2,3].reduce((s,i)=>s*(1+(h[i]-l[i])/2),1)<=lim4){
      const [low,high]=fourth(l,h);if(low>a||high<b)fourthCount++;
      a=Math.max(a,low);b=Math.min(b,high);if(a>b)throw Error("empty fourth");
    }}
   uuu=uu;vvv=vv;uu=u;vv=v;u=c;v=d;visits++;
  }
  if(j===L&&b>1)return {h:t,fail:b,visits,gains,tries3,gains3,fourthCount};
  for(;j<L;){
   const o=j&31,k=Math.min(32-o,L-j),p=j>>>5,mask=msk(k),
         x=(W[p]>>>o)&mask,y=pre(x),out=((y<<1)^(-a))&mask;
   Q[p]=(Q[p]&~(mask<<o))|(out<<o);a^=(y>>>(k-1))&1;b=a;j+=k;
  }
  Q[L>>>5]=(Q[L>>>5]&~(1<<(L&31)))|((a&1)<<(L&31));
  if(last.length){
   const [S,Sl,Sh]=last.pop();last.push([F,flo,fhi,farHot]);[F,O,W,Q]=[O,W,Q,S];[flo,olo,lo,nl]=[olo,lo,nl,Sl];[fhi,ohi,hi,nh]=[ohi,hi,nh,Sh];
  }else{
   last.push([F,flo,fhi,farHot]);[F,O,W,Q]=[O,W,Q,new Uint32Array(K)];[flo,olo,lo,nl]=[olo,lo,nl,new Uint32Array(N)];[fhi,ohi,hi,nh]=[ohi,hi,nh,new Uint32Array(N)];
  }
  farHot=oldHot;oldHot=hot;hot=next;
 }
 return {h:par.length,visits,gains,tries3,gains3,fourthCount};
}

const [q,A]=diagonal(10000),P=primes(50000),i=P.indexOf(q);
const G=P.slice(i+1,i+4001).map((p,j)=>((p-P[i+j])/2)&1);
for(const [H,n,m] of [[64,2110,94],[96,1733,82],[128,1363,66]]){
 const z=tripleGrow(A,G,H,48,24);
 if(q!==9973||z.h!==n||z.fourthCount!==m)throw Error([H,z.h,z.fourthCount]);
}
```

For the infinite conjecture, the missing issue remains a way to obtain enough new binary sites from actual prime adjacency, or a certified bound on the nonbinary prefix. Adding ever more local strides is not itself an infinite renewal argument.

## A strict horizon gain at cap 32

With the same prime anchor 9,973, third-stride budget 48, and a larger fourth middle-tuple budget of 120, the cap-32 robust horizon increases from **2,640 to 2,665**. There are 351 strict local improvements in this replay. This is a guaranteed statement for all continuations matching the actual gap parities and staying below the stated cap; inclusion of the actual magnitudes requires checking that cap separately. The existing functions suffice:
```js
const small=tripleGrow(A,G,32,48,0),large=tripleGrow(A,G,32,48,120);
if(small.h!==2640||large.h!==2665||large.fourthCount!==351)throw Error("cap32");
```
