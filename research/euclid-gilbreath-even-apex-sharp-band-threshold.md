# The even-apex two-gap band threshold is sharp

Keep the actual consecutive-prime ancestry through 80,420,113, and vary the two terminal half-gaps synthetically. At depth 4,692,520, [Gauss's band law](https://github.com/eliottcassidy2000/math/blob/077b8899d73a0918ecd059b6037ba1fcd32bc745/research/gauss-gilbreath-even-apex-two-gap-small-threshold.md) says that for every penultimate half-gap u≥2,345,741 the positive final gaps yielding 1 form 2,346,261 disjoint parity bands of total size 1,375,051,397,221 (including a stationary first band ending at 1,172,686).

That threshold is sharp: at **u=2,345,740** the answer is **one** band, every positive even final gap through **5,502,821,706,496** (2,751,410,853,248 inputs). The replay at the threshold and one above it agrees with the proved stable count. This is not a claim about the primality of either appended endpoint.

## Exact streaming inversion

After constructing the old diagonal B via [Weil's integer collar and Pascal transform](https://github.com/eliottcassidy2000/math/blob/1cd1759336f8bb965b63643b18b76c968a19ef9a/research/weil-gilbreath-two-gap-bands-at-the-even-apex.md), the three u values tested exceed S=sum B. Consequently the penultimate diagonal consists of centers c_i=u−Σ_{j<i}B_j, monotonically increasing in the reverse sweep; adjacent increases are at most 6.

Invert the absolute fold with center a by translating the existing set by a, and also reflecting its part in [0,a] across a. Use canonical disjoint intervals of the appropriate step-two lattice. The inverse images have a common parity, so merging touching intervals preserves the whole set. Once a rightmost interval begins more than 2 above the upcoming centers and those centers are at least 6, count it and retire it: its minimum will thereafter only translate forward by at least 6, while the centers advance by at most 6. New reflected points are always at or below the current center and cannot merge into a retired interval. Disjoint plus intervals retain their separation under translation. No large intervals are enumerated point by point and no final band inventory is stored; the live register never contains more than three intervals in these checks.

## Exact replay (JavaScript)

```js
const answer=(()=>{
const output=(()=>{
const X=80420113,S=new Uint8Array((X>>1)+1);S[0]=1;
for(let p=3;p*p<=X;p+=2)if(!S[p>>1])for(let x=p*p;x<=X;x+=2*p)S[x>>1]=1;
const A=new Uint8Array(4800000),B=[];let p0=3,N=0;
for(let p=5;p<=X;p+=2)if(!S[p>>1]){const h=(p-p0)/2;if(h>255)throw Error("gap overflow");A[N++]=h;p0=p;}
if(N!==4692519||p0!==X)throw Error("anchor");
let n=N;for(let r=0;r<174;r++){B.push(A[n-1]);for(let i=0;i<n-1;i++){const d=A[i+1]-A[i];A[i]=d<0?-d:d;}n--;}
const old=A.subarray(0,n);if(old.some(x=>x>1))throw Error("not binary");
old.reverse();
for(let h=1;h<n;h*=2)for(let i=0;i<n;i+=2*h)for(let j=i+h;j<Math.min(i+2*h,n);j++)old[j]^=old[j-h];
const depth=N+1,m=depth/2,end=depth-1,get=i=>i<174?B[i]:old[i-174];
let Ssum=0,maxB=0;for(let i=0;i<end;i++){let b=get(i);Ssum+=b;maxB=Math.max(maxB,b);}

function exact(u){
 let A=[[1,1]],a=u-Ssum,points=0,bands=0,peak=1;
 for(let i=depth-2;i>=0;i--){
  const next=a+get(i);const L=[];
  for(let j=0;j<A.length&&A[j][0]<=a;j++){
   const [l,h]=A[j],m=Math.min(h,a-((a-l)&1));
   L.push([a-m,a-l]);
  }
  L.reverse();
  for(const [l,h] of A){
   const x=l+a,y=h+a,p=L.at(-1);
   if(p&&x<=p[1]+2)p[1]=Math.max(y,p[1]);else L.push([x,y]);
  }
  A=L;peak=Math.max(peak,A.length);
  if(i>0&&next>=6){const future=next+get(i-1);
   while(A.length&&A.at(-1)[0]>future+2){
    const [l,h]=A.pop();points+=(h-l)/2+1;bands++;
   }
  }
  a=next;
 }
 // The loop above processes c_(depth-1) through c_1; process c_0=u now.
 const L=[];for(let j=0;j<A.length&&A[j][0]<=a;j++){const [l,h]=A[j],m=Math.min(h,a-((a-l)&1));L.push([a-m,a-l]);}L.reverse();
 for(const [l,h] of A){const x=l+a,y=h+a,p=L.at(-1);if(p&&x<=p[1]+2)p[1]=Math.max(y,p[1]);else L.push([x,y]);}
 let low=null;for(const [l,h] of L){const q=l===0?2:l;if(q<=h){points+=(h-q)/2+1;bands++;if(low===null)low=[q,h];}}
 return {u,points,bands,low,peak};
}
return [2,3,4].map(a=>exact(Ssum+a));
})();
return output;
})();
const expected=[[2345740,2751410853248,1,5502821706496],[2345741,1375051397221,2346261,1172686],[2345742,1375051397221,2346261,1172686]];
if(JSON.stringify(answer.map(x=>[x.u,x.points,x.bands,x.low[1]]))!==JSON.stringify(expected))throw Error(JSON.stringify(answer));
console.log(answer);
```
