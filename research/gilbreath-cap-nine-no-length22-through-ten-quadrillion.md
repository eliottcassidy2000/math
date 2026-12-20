# The finite cap-nine ceiling is 21 through 10^16

For prime starts above 41 and at most 10^16, no cap-nine fixed-residue run in the depth-three half-gap difference row has **22 positive multiples of three**. This lowers the [length-23 exclusion](https://github.com/eliottcassidy2000/math/blob/765406620c197dae866cd94a62b3441ade0eeaf1/research/gilbreath-cap-nine-no-length23-through-ten-quadrillion.md) by one in the same interval. It does not assert that 21 occurs.

The 1155-wheel catalogue has **248** marked words at length 22, of which **120** survive the prime-13 test. Only residue-zero needs scanning here (the other lanes stop at 9 and 6). In common k coordinates for N+2310k, overlaps at 24 selected sites give 14 groups: sizes 15,3,7,4,14,3,3,14,4,7,3,14,15,14. The wheel through 41 gives 35,843,596 group/phase classes, with four groups empty. Stripes at 43 and 47 leave **705,462,622 marked candidate starts** above 10007. Every mark is excluded at some selected site by a prime at most **5413**. Of these marks, 52 pass cutoff 1291.

The least-blocker cutoff is sharp for this scan. At phase 1142 the word `9848781518151876267848762` with start 9235713214625179 has selected site

    9235713214625237 = 5413 × 1706209720049,

and no selected site has a smaller prime divisor. Start 42 through 10007 is covered by a direct prime sieve through 20,000, where even the entire scanned range has maximum four; any length-22 cap-nine block beginning by 10007 would end by 10457.

## Exact replay

Use the two-stripe construction from the [10^17 length-24 result](https://github.com/eliottcassidy2000/math/blob/02f8c3fa2e43273cf63a0e5d2d2b45d32ea38b6f/research/gilbreath-cap-nine-no-length24-through-100-quadrillion.md), now using threshold 24. Intersections of the masks are tested in the common physical frame as in the [cross-length closure proof](https://github.com/eliottcassidy2000/math/blob/419f128a0baa363fe16ac705c08f02d3d6b19b5ce/research/gilbreath-cap-nine-cross-depth-closure-doublet.md). This avoids merging words merely because they have the same unshifted gap shape. With at most 15 words in any group, Uint16 tables retain all named bits. Physical endpoint comparisons and the final witnesses use exact integer arithmetic; progression indices fit safely in Number.

```js
const catalog=function(L){
const W=1155,D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c)),valid=Array.from({length:2*W},(_,i)=>[3,5,7,11].every(p=>i%p)),U=x=>valid[(x+W)%W],G=new Map(),R=new Map();
for(let u=0;u<W;u++)if(U(u))for(let a=1;a<=9;a++)for(let b=1;b<=9;b++)for(let c=1;c<=9;c++){let d0=D(a,b,c);if(d0%3||!U(u-c)||!U(u-c-b)||!U(u-c-b-a))continue;
let s=1000*u+100*a+10*b+c;let out=[];for(let d=1;d<=9;d++)if(U(u+d)&&D(b,c,d)%3===0&&D(b,c,d)!==d0){let q=(u+d)%W*1000+100*b+10*c+d;out.push(q);if(!R.has(q))R.set(q,[]);R.get(q).push(s);}G.set(s,out);}
let A=[new Set(G.keys())];for(let i=0;i<L;i++){let B=new Set();for(let u of A[i])for(let v of G.get(u))B.add(v);A.push(B);}
let T=[];function back(k,v,w){if(k){for(let p of R.get(v)??[])if(A[k-1].has(p))back(k-1,p,(v%10)+w);}else{w=String(v%1000)+w;let d=[...w].reduce((s,x)=>s+Number(x),0),total=(Math.floor(v/1000)-Number(w[0])-Number(w[1])-Number(w[2])+W)%W;T.push([w,total,d]);}}
for(let v of A[L])back(L,v,"");return T.sort((a,b)=>a[1]-b[1]||a[0].localeCompare(b[0]));
};
function scan(rows,lo,hi,top,onGroup){
const primes=[];for(let p=13;p<=top;p+=2){let yes=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){yes=false;break;}if(yes)primes.push(p);}
const wheel=primes.filter(p=>p<=41), block=primes.filter(p=>p>=53), join=[43,47], J=43*47;
const masks=rows.map(([w,s])=>{let N=2*s%1155;if(!(N%2))N+=1155;let o=[N];for(let g of w)o.push(o.at(-1)+2*+g);return o;});
const todo=new Set(masks.map((_,i)=>i)),groups=[];while(todo.size){let S=[[...todo][0]];todo.delete(S[0]);for(let i of S)for(let j of [...todo])if(masks[i].filter(o=>masks[j].includes(o)).length>=24){S.push(j);todo.delete(j);}groups.push(S);}
const out=[];
for(const [gi,S] of groups.entries()){
let all=(1<<S.length)-1,sites=[...new Set(S.flatMap(i=>masks[i]))], W=1, A=[0],F=[all];
function table(p){let t=new Uint16Array(p),inv=1;while((2310*inv)%p!==1)inv++;for(let x of sites){let bits=0;S.forEach((i,j)=>{if(masks[i].includes(x))bits|=1<<j;});t[((p-x%p)*inv)%p]|=bits;}return t;}
for(const p of wheel){const Z=table(p),B=[],C=[];for(let i=0;i<A.length;i++)for(let d=0,a=A[i];d<p;d++,a+=W){const v=F[i]&~Z[a%p];if(v){B.push(a);C.push(v);}}A=B;F=C;W*=p;}
const hiK=S.map(i=>Number((hi-BigInt(masks[i][0]))/2310n));
const loK=S.map(i=>Number((lo-BigInt(masks[i][0])+2309n)/2310n));
const hi0=Math.max(...hiK),lo0=Math.min(...loK), jmax=Math.floor(hi0/W),jmin=Math.max(0,Math.floor(lo0/W));
const Z43=table(43),Z47=table(47),via=Array(J);
for(let r=0;r<J;r++){let a=r%43,b=r%47,aa=W%43,ab=W%47;
  let t=[];for(let j=jmin;j<=jmax;j++){let v=all&~Z43[(a+j*aa)%43]&~Z47[(b+j*ab)%47];if(v)t.push(j,v);}
  via[r]=Int32Array.from(t);
}
const tab=block.map(table), shift=block.map(p=>Int32Array.from({length:jmax+1},(_,j)=>j*(W%p)%p)),sh=block.map(p=>W%p),phase=new Int32Array(block.length),valid=new Int8Array(block.length);
let max=0,above=0,afterTwo=0,wit=[],live=[];
function pop(x){let c=0;while(x){x&=x-1;c++;}return c;}
for(let i=0;i<A.length;i++){
 const a=A[i], mask=F[i], data=via[a%J];valid.fill(0);
 const low=Math.ceil((lo0-a)/W), high=Math.floor((hi0-a)/W);
 for(let z=0;z<data.length;z+=2){const j=data[z];if(j<low)continue;if(j>high)break;
  let v=mask&data[z+1];if(!v)continue;
  const k=a+j*W;if(j===low||j===high)for(let b=0;b<S.length;b++)if(k<loK[b]||k>hiK[b])v&=~(1<<b);
  if(!v)continue;afterTwo+=pop(v);
  for(let b=0;b<block.length&&v;b++){const p=block[b];if(!valid[b]){valid[b]=1;phase[b]=a%p;}let r=phase[b]+shift[b][j];if(r>=p)r-=p;
   const hit=v&tab[b][r];if(hit){if(p>1291)above+=pop(hit);if(p>max){max=p;const e=31-Math.clz32(hit);wit=[String(2310n*BigInt(k)+BigInt(masks[S[e]][0])),rows[S[e]]];}v^=hit;}}
  if(v)for(let b=0;b<S.length;b++)if(v&(1<<b))live.push([String(2310n*BigInt(k)+BigInt(masks[S[b]][0])),rows[S[b]]]);
 }
}
const r={gi,size:S.length,classes:A.length,W,jmin,jmax,afterTwo,max,above,wit,live};out.push(r);onGroup(r);
}
return out;
}
function small(N){
 const comp=new Uint8Array(N+1);for(let p=2;p*p<=N;p++)if(!comp[p])for(let j=p*p;j<=N;j+=p)comp[j]=1;
 const P=[];for(let n=3;n<=N;n+=2)if(!comp[n])P.push(n);
 let max=0,hit=[], run=0,begin=0;const D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c));let prev=0;
 for(let j=P.findIndex(p=>p>41);j+4<P.length;j++){
  const a=(P[j+1]-P[j])/2,b=(P[j+2]-P[j+1])/2,c=(P[j+3]-P[j+2])/2,d=(P[j+4]-P[j+3])/2;
  const x=Math.abs(D(a,b,c)-D(b,c,d));
  if(Math.max(a,b,c,d)>9||!x||x%3){run=0;continue;}
  if(!run)begin=j;
  run++;
  if(P[begin]>41&&run>=max){if(run>max){max=run;hit=[];}if(hit.length<20)hit.push([P[begin],P[j+4]]);}
 }
 return [max,hit];
}
const all=catalog(22);
const rows=all.filter(([w])=>{let t=0,S=new Set([0]);for(const g of w){t+=Number(g);S.add(t%13);}return S.size<13;});
if(all.length!==248||rows.length!==120||small(20000)[0]!==4)throw Error("catalog or short prefix");
const r=scan(rows,10008n,10000000000000000n,10007,()=>{});
const got=r.map(z=>[z.gi,z.afterTwo,z.above,z.max,z.live.length]);
const want=[[0,130948833,7,5413,0],[1,0,0,0,0],[2,62850880,4,1823,0],[3,69156848,6,2011,0],[4,44895016,1,1439,0],[5,0,0,0,0],[6,0,0,0,0],[7,44888751,3,2017,0],[8,69152580,13,2069,0],[9,62849548,4,3499,0],[10,0,0,0,0],[11,44886425,6,2861,0],[12,130942238,7,1871,0],[13,44891503,1,1543,0]];
if(JSON.stringify(got)!==JSON.stringify(want)||r[0].wit[0]!=="9235713214625179")
 throw Error("length-22 stripe replay");
```

Only selected sites are tested. No statement about attainment, unbounded caps, the prime-2 wall, or Gilbreath's conjecture follows.
