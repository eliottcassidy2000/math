# The first five million primes hand off through cap four at depth 161

[The million-prime cap-six fixture](https://github.com/eliottcassidy2000/each-problem/blob/e191a1e7eef56032a68ebe0fbff791156b892a36/gilbreath/cap-six-wall-million-prime-prefix-four-witnesses.md) directly checks a finite wall until it reaches a cap, then certifies its remainder using a few named heights. Extending to the first **five million consecutive primes**, including 2 and ending at **86,028,121**, produces an earlier-than-cap-two exact stopping rule on the whole remaining triangular tail. Here cap is the maximum *even off-wall height*, and depth is counted from the prime row.

| Prefix size | Last prime | First depth at cap ≤8 | First depth at cap ≤6 | Actual cap then |
|---:|---:|---:|---:|---:|
| 1,000,000 | 15,485,863 | 139 | 141 | 6 |
| 2,000,000 | 32,452,843 | 159 | 161 | 4 |
| 3,000,000 | 49,979,687 | 159 | 161 | 4 |
| 4,000,000 | 67,867,967 | 159 | 161 | 4 |
| 5,000,000 | 86,028,121 | 159 | 161 | 4 |

The direct fold checks the leading 1 at every positive depth through 161. The replay checks the finite tail by the cap-six interval rule and, independently, verifies the sharper cap-four stopping condition. Using the cap-six certificate alone at depth 161 takes five initial forced bits plus separators at coordinates 5 and 45. Its last odd-block length record in all four large prefixes is (time 1,451,678, length 25). This is not a fixed-anchor gap bound on the actual infinite prime array.

## Saving the two separator reads at the verified cap-four row

Divide the off-wall entries by two, obtaining x in {0,1,2}. At depth 161 its first nonzero entry is **x_5=1**, at zero-based coordinate 5. Its parity at that position already certifies its exact value under the cap. Checking only the five high bits at coordinates **0,1,2,3,4** therefore suffices, given the cap and parity. Before the first 1 reaches the left edge the off-wall values there are zero; afterward the ancestral interval always contains that seed 1, so its apex is binary by the [mixed-hull cap-two law](https://github.com/eliottcassidy2000/each-problem/blob/8b120796ae8445e89db7f5a5f2224889a3741239/gilbreath/cap-two-fixed-parity-global-pascal-screen.md). The actual anchored wall remains 1 by the [cap-four rule](https://github.com/eliottcassidy2000/math/commit/779d62f24d013d275d1a0890bd34c975b45e564a).

Five is optimal among high-bit coordinate probes on this supplied parity and cap. If any of these slots is unread, changing that single 0 to 2 preserves all parity and observed highs but makes the first nonzero a raw height 4, which yields a leading 3 on the wall at its first arrival. The five checks do not certify the cap or the earlier 161 folds. The same lower bound holds for arbitrary adaptive XORs of the high bits: fix every other high bit, and follow the safe transcript with all five uncertain high bits zero. Fewer than five linear answers leave a nonzero vector in the kernel on these five coordinates. That input has the same transcript but a first nonzero raw height 4, so the entire tail test is wrong. Thus five is exact in both high-bit models (but no lower bound is claimed for a different arithmetic read of the raw prime data). An independent direct replay using only the first 169 primes gives the depth-161 prefix (1,0,0,0,0,0,2,2).

## Every prefix of a supplied cap-six row with one scan

The [cap-six wall clock](https://github.com/eliottcassidy2000/math/blob/137b4337052c2529b90f9eba5bb7642e342ab412/research/gilbreath_anchored_cap_six_pascal_block_clock_20261215.md) and the optimal interval certificate extend from a completed row to all of its prefixes without starting over. Compute the parity transform q of the whole row once; its restriction is exactly the transform of each prefix. At time t in an odd block started at j require a separator in [t−j,t]. The left endpoint t−j is a reset-and-ramp counter. A non-record left endpoint is redundant because an earlier record (or earlier larger left endpoint) gave a contained interval. Right endpoints are in increasing order by construction. At a new record, if the previous chosen separator is left of the interval, choose the latest true separator up to t; if none lies in the interval, this prefix and all longer prefixes fail. Before the first odd time, the high bits themselves are forced. That is one linear pass after the O(n log n) transform and gives the optimal clean coordinate certificate for every prefix of the fixed supplied row. It does not compute the first capped depth of all longer prime prefixes without computing their actual heights.

**Replay A** sieves through the five-millionth prime, folds the large board in place, reads the smaller prefixes as exact restrictions, and runs the cap-six certificate. **Replay B** compares the all-prefix scan against direct folds and exhaustive separator search on all supplied cap-six rows through seven off-wall positions (145,636 prefix decisions).

```js
const GOALS=[1000000,2000000,3000000,4000000,5000000], N=GOALS.at(-1), LIM=86028121;
const mark=new Uint8Array((LIM+1)>>1), P=new Uint32Array(N);let count=1;P[0]=2;
for(let p=3;p<=LIM&&count<N;p+=2){if(mark[p>>1])continue;P[count++]=p;if(p*p<=LIM)for(let j=p*p;j<=LIM;j+=2*p)mark[j>>1]=1;}
if(count!==N||P[N-1]!==LIM)throw Error([count,P[N-1]]);
const A=new Uint16Array(N-1);for(let j=0;j<A.length;j++)A[j]=P[j+1]-P[j];
function late(t,m){
 const L=m-t-1,X=new Uint8Array(L), q=new Uint8Array(L),last=new Int32Array(L);let s=-1,H=0;
 for(let i=0;i<L;i++){let x=A[i+1]/2;if(!Number.isInteger(x)||x>3)throw Error([m,t,i,x]); X[i]=x;q[i]=x&1;if(x===1||x===2)s=i;last[i]=s;H=Math.max(H,x);}
 for(let step=1;step<L;step*=2)for(let u=0;u<L;u+=2*step)for(let k=u+step,j=u;k<Math.min(u+2*step,L);k++,j++)q[k]^=q[j];
 let j=0;while(j<L&&!q[j]){if(X[j]>1)throw Error([m,"initial",j]);j++;}
 const init=j, hits=[],records=[];let max=0,r=-1,completed=0;
 while(j<L){let k=j+1;while(k<L&&!q[k])k++;
  let len=k-j;if(len>max){records.push([j,len]);for(let i=max;i<len;i++){
   if(last[j+i]<i)throw Error([m,"required",j,i]);
   if(r<i){r=last[j+i];hits.push(r);}
  }max=len;} completed++;j=k;
 }
 const nonzero=X.findIndex(x=>x!==0); if(H<=2&&nonzero!==-1&&X[nonzero]!==1)throw Error([m,"cap4",nonzero,X[nonzero]]);
 return {m,last:P[m-1],t,H:2*H,init,hits,max,lastRecord:records.at(-1),records:records.length,blocks:completed,capFourFirstNonzero:H<=2?nonzero:null};
}
let cap8={},cap6={},done=new Set(),steps=[];
for(let t=1;t<N;t++){
 let l=N-t;if(A[0]!==1)throw Error(["early",t,A[0]]);
 let p8=l,p6=l;
 for(let i=1;i<l;i++){const z=A[i];if(p6===l&&z>6)p6=i;if(p8===l&&z>8){p8=i;break;}}
 if(t%25===0)steps.push([t,p8+t,p6+t]);
 for(let g of GOALS){
  if(!cap8[g]&&t+p8>=g)cap8[g]=t;
  if(!done.has(g)&&t+p6>=g){cap6[g]=late(t,g);done.add(g);console.log({...cap6[g],cap8:cap8[g]});}
 }
 if(done.size===GOALS.length)break;
 for(let i=0;i+1<l;i++){let z=A[i+1]-A[i];A[i]=z<0?-z:z;}
}
console.log({steps,cap8,all:done.size});
```

```js
function prefix(X){
 const q=X.map(x=>x&1);
 for(let m=1;m<q.length;m*=2)for(let j=0;j<q.length;j++)if(j&m)q[j]^=q[j^m];
 let start=-1,last=-1,cover=-1,record=-1,reads=0,forced=0,safe=true;
 return X.map((x,t)=>{if(x===1||x===2)last=t;if(q[t])start=t;
  if(start<0){forced++;if(x>1)safe=false;}
  else{const i=t-start;if(i>record){record=i;
   if(last<i)safe=false;
   else if(cover<i){cover=last;reads++;}
  }}
  return {safe,count:reads+forced};
 });
}
function independent(X){
 let Z=X.map(x=>x&1),q=[];while(Z.length){q.push(Z[0]);Z=Z.slice(1).map((x,i)=>x^Z[i]);}
 let start=-1,forced=0,a=[];
 for(let j=0;j<X.length;j++){if(q[j])start=j;if(start<0)forced++;else a.push([j-start,j]);}
 let caps=[1,...X.map(x=>2*x)],safe=true;while(caps.length){if(caps[0]!==1){safe=false;break;}caps=caps.slice(1).map((x,i)=>Math.abs(x-caps[i]));}
 if(!safe)return {safe};
 let best=Infinity;
 for(let w=0;w<1<<X.length;w++){
  if(a.every(([i,j])=>X.some((x,k)=>(w>>k&1)&&i<=k&&k<=j&&(x===1||x===2)))){
   let c=0;for(let b=w;b;b&=b-1)c++;best=Math.min(best,forced+c);
  }
 }
 return {safe,count:best};
}
let count=0;for(let n=1;n<=7;n++)for(let b=0;b<4**n;b++){
 const X=Array.from({length:n},(_,i)=>(b>>(2*i))&3),Z=prefix(X);
 for(let i=0;i<n;i++){let a=independent(X.slice(0,i+1)),v=Z[i];if(v.safe!==a.safe||(a.safe&&v.count!==a.count))throw Error([X,i,a,v]);count++;}
}
console.log({count});
```
