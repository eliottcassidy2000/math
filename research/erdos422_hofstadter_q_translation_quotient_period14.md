# Translation quotient for the first Hofstadter Q lift

The [earlier parity-lift test](https://github.com/eliottcassidy2000/math/commit/6a8d61433f98d57b5bee4d0c5d310ed1c7336741) excluded eventual increment periods through 13; period 14 hit a search budget. **Period 14 is now excluded**, with no bound on the integer values of the periodic correction. The first lift alone cannot then exclude 16: a literal first-lift chart exists, but it cannot be lifted to an integer tail.

The key new reduction is that Q(n+c) obeys the same late recurrence, with both addresses shifted together. A chart r of z(n)=2Q(n)−n is transformed to r'(i)=r(i+c)+c mod 2p. This is an action of the 2p shifts, including the half-output translation from shifting by p. Minimize r'(0) over this action. A representative then satisfies 0≤r_0<p and r_0≤(r_i+i) mod p for every i. This normalization loses no possible exact tail; it also preserves first-lift feasibility because translating a chart together with z(n) preserves the congruence modulo 4p at every phase. The quotiented period-14 scan closes after 1,023,875 nodes. For example at period 12 it uses 101,131 rather than 1,960,324. This is the same distinction between compatible shifts and independent phase labels as in the [wheel lift bookkeeping](https://github.com/eliottcassidy2000/abstract-structures/commit/20635910ee99982344096d3dd6267924572c1e97), but here it is an actual symmetry of a nonlinear recurrence.

## Honest failure at period 16

The first surviving normalized chart in this search is

```
0, 7, 30, 13, 28, 11, 26, 9, 8, 23, 6, 21, 4, 19, 2, 17
```

It obeys the base relation at both phases and admits a first parity lift. Nevertheless, in the exact linear equations on z_i=r_i+32k_i, subtracting row 25 from row 9 gives 4(k_9−k_1)=−2. This kills the chart over the integers; it is a genuinely second-bit obstruction. Other period-16 charts have not been excluded. [Erdős #422](https://www.erdosproblems.com/422) still asks about omissions (and legality is independently open); [Pinn](https://arxiv.org/abs/chao-dyn/9803012) offers experimental scaling, not an eventual period.

## Replay

```js
function search(p,lim=5e6){
 const M=2*p,z=new Int16Array(p).fill(-1),mask=(1<<p)-1,m=x=>((x%p)+p)%p;
 let nodes=0,solution=null,limit=false;
 const coef=new Int16Array(p);
 function dfs(k){
  nodes++;if(nodes>lim){limit=true;return;}
  const dom=new Int32Array(p).fill(mask);
  if(k===0){for(let t=0;t<p/2;t++){z[0]=2*t;dfs(1);z[0]=-1;if(solution||limit)break;}return;}
  for(let i=1;i<p;i++){
   const test=v=>z[0]<=((v+i)%p);
   if(z[i]>=0){if(!test(z[i]))return;}
   else{
    let d=0;for(let j=0;j<p;j++)if(test(2*j+i%2))d|=1<<j;
    if(!d)return;
    dom[i]=d;
   }
  }
  for(let n=0;n<p;n++){
   const x=z[m(n-1)],y=z[m(n-2)];if(x<0||y<0)continue;
   const a=m((n+1-x)/2),b=m((n+2-y)/2),c=m(a+p/2),d=m(b+p/2),rhs=(3-x-y)/2;
   for(const [bound,rs,vs] of [[p,rhs,[[n,1],[a,-1],[b,-1]]],[M,0,[[a,1],[b,1],[c,-1],[d,-1]]]]){
    coef.fill(0);for(const [j,v] of vs)coef[j]+=v;
    let left=rs,t=-1,count=0;
    for(let j=0;j<p;j++)if(coef[j]){if(z[j]>=0)left-=coef[j]*z[j];else{t=j;if(++count>1)break;}}
    if(!count&&left%bound!==0)return;
    if(count===1){
     let valid=0,d=dom[t];
     while(d){const j=31-Math.clz32(d&-d);d&=d-1;if((coef[t]*(2*j+t%2)-left)%bound===0)valid|=1<<j;}
     if(!valid)return;dom[t]=valid;
    }
   }
  }
  if(k===p){
   let s=0;for(let n=0;n<p;n++){const x=z[m(n-1)],y=z[m(n-2)],a=m((n+1-x)/2),b=m((n+2-y)/2);s^=((3-2*(z[n]-z[a]-z[b])-x-y)/M)&1;}
   if(!s)solution=Array.from(z);return;
  }
  let j=-1,best=p+1;
  for(let i=0;i<p;i++)if(z[i]<0){let w=dom[i],s=0;while(w){w&=w-1;s++;}if(s<best){best=s;j=i;}}
  let d=dom[j];while(d){const t=31-Math.clz32(d&-d);d&=d-1;z[j]=2*t+j%2;dfs(k+1);z[j]=-1;if(solution||limit)return;}
 }
 dfs(0);return {p,nodes,solution,limit};
}
const cases=[[2,4],[4,23],[6,119],[8,1318],[10,8699],[12,101131],[14,1023875]];
for(const [p,n] of cases){
 const a=search(p,2e6);
 if(a.nodes!==n||a.solution||a.limit)throw Error(JSON.stringify(a));
}
const p=16,a=search(p,3e6),r=a.solution;
if(String(r)!=="0,7,30,13,28,11,26,9,8,23,6,21,4,19,2,17")throw Error("missing chart");
function row(n){
 const m=x=>(x%p+p)%p,i=m(n),j=m(n-1),k=m(n-2),u=m((n+1-r[j])/2),v=m((n+2-r[k])/2);
 const A=Array(p+1).fill(0);
 A[i]+=2;A[u]-=2;A[v]-=2;A[j]++;A[k]++;
 A[p]=(3-2*(r[i]-r[u]-r[v])-r[j]-r[k])/(2*p);
 return A;
}
const B=row(25);
const D=row(9).map((x,i)=>x-B[i]);
if(D[1]!==-4||D[9]!==4||D[16]!==-2||D.filter(Boolean).length!==3)throw Error(D);
```
