# Deeper shared supports cut the wall-free Gilbreath read count to 10,735

For the same measured 8,192-gap panel from 3 to 84,053 and exactly the same source caps and mod-4 observations as in [Hadamard's two-level observer](https://github.com/eliottcassidy2000/math/blob/41818d82dd3044fd47682c167a87d1610d134af4/research/hadamard-gilbreath-wall-free-two-level-supports.md), a 16-level observer needs **10,735 off-wall color bits**, compared with 23,308 at two levels. Neither reads any later wall color. In both cases the full supported row is binary by depth 64, so every later integer row is a binary XOR update and its wall is automatically at most one.

| Lookback | Off-wall bits | Last query depth | Full reset depth |
|---:|---:|---:|---:|
| 2 | 23,308 | 61 | 64 |
| 3 | 15,377 | 60 | 64 |
| 4 | 12,724 | 55 | 64 |
| 5 | 11,676 | 55 | 64 |
| 6 | 11,244 | 55 | 64 |
| 8 | 10,888 | 55 | 64 |
| 12 | 10,756 | 55 | 64 |
| 16 | 10,735 | 55 | 64 |

The finite calculation is a prescribed greedy reader, not a proof of a minimum query count over all possible algorithms. It still uses individual source upper bounds and off-wall answers from the measured panel. It neither uses a canceled-middle shortcut nor proves Gilbreath for the actual infinite prime sequence.

## Grow a candidate triangle down its right boundary

For a current cell at row t, look h=min(t,lookback) levels backward. Enumerate choices of the h+1 entries in its oldest row, with each entry inside its already recorded support. As each new rightmost leaf is appended, compute each new right-boundary value by the integer absolute-difference update, using the previous right boundary at the matching level. Reject the partial triangle as soon as one computed value is outside its stored support. A candidate apex is retained exactly when at least one full assignment survives. No copy of a shared middle value is ever made. One can stop when every candidate in the one-row upper support has been hit.

The true triangle is always among the candidates. The parity of each resulting cell is already fixed by the source via XOR; request the second residue bit only at off-wall sites with both possible colors. If a deeper observer has smaller prefix domains than a shallower one, its admitted triangles restrict to admitted shallower triangles. A skipped read in the deeper observer already has the true class, since the actual value survives; a read skipped by the shallower observer cannot be necessary in the smaller support. Thus the query sets are nested by lookback under this particular observation schedule. The replay checks the true-value containment and every intermediate wall without using those checks as inputs to the filter.

## Standalone exact replay

~~~js

const K=8192,S=100000,is=new Uint8Array(S),p=[];
for(let n=2;p.length<K+2;n++) if(!is[n]) {p.push(n);for(let j=n*n;j<S;j+=n)is[j]=1;}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2)),H=Math.max(...a),ar=a.slice(), rows=[Uint8Array.from(a,x=>x&63)];
for(let t=1;t<=100;t++){let row=new Uint8Array(K-t);for(let i=0;i<K-t;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);row[i]=ar[i]&63;}rows.push(row);}


function run(d){
 const W=20,R=d+1;
 const F=Array.from({length:R},()=>({v:new Uint8Array(K*W),l:new Uint8Array(K),a:new Uint32Array(K),b:new Uint32Array(K)}));
 function push(row,i,v){row.v[i*W+row.l[i]++]=v;if(v<32)row.a[i]|=1<<v;else row.b[i]|=1<<(v-32);}
 function has(row,i,v){return v<32?(row.a[i]>>>v)&1:(row.b[i]>>>(v-32))&1;}
 for(let i=0;i<K;i++)for(let z=(a[i]&3)||4;z<=a[i];z+=4)push(F[0],i,z);
 let cnt=0,last=0,max=0,t=0;const edge=new Uint8Array(R*R),marks=new Int32Array(H+1),tmp=new Uint8Array(H+1);let stamp=0;
 for(t=1;t<=100;t++){
  const dd=Math.min(d,t),start=t-dd,base=F[start%R],prior=F[(t-1)%R],out=F[t%R];
  out.l.fill(0);out.a.fill(0);out.b.fill(0);max=0;
  const levels=Array.from({length:dd},(_,j)=>F[(start+j)%R]);
  for(let i=0;i<K-t;i++){
   ++stamp;let n=0;
   for(let x=0;x<prior.l[i];x++)for(let y=0;y<prior.l[i+1];y++){
    let v=Math.abs(prior.v[i*W+x]-prior.v[(i+1)*W+y]);
    if(marks[v]!==stamp){marks[v]=stamp;tmp[n++]=v;}
   }
   if(dd>1&&n>1){
    let remain=n;
    function feed(j){
     const at=i+j;
     choices:for(let f=0;f<base.l[at];f++){
      let v=base.v[at*W+f];edge[j*R]=v;
      for(let h=1;h<=j;h++){
       v=Math.abs(v-edge[(j-1)*R+h-1]);
       if(h<dd&&!has(levels[h],at-h,v))continue choices;
       edge[j*R+h]=v;
      }
      if(j===dd){if(marks[v]===stamp){marks[v]=-stamp;if(!--remain)return true;}}
      else if(feed(j+1))return true;
     }
     return false;
    }
    feed(0);let w=0;for(let j=0;j<n;j++)if(marks[tmp[j]]===-stamp)tmp[w++]=tmp[j];n=w;
   }
   let colored=0;for(let j=0;j<n;j++){const v=tmp[j];if((v&1)!==(rows[t][i]&1))throw Error("parity");colored|=1<<(v&3);}
   const ask=i>0&&!!(colored&(colored-1));if(ask){cnt++;last=t;}
   for(let j=0;j<n;j++){
    const v=tmp[j];if(ask&&(v&3)!==(rows[t][i]&3))continue;
    push(out,i,v);max=Math.max(max,v);
    if(i===0&&v>1)throw Error("wall "+[d,t,v]);
   }
   if(!has(out,i,rows[t][i]))throw Error("removed actual value");
  }
  if(max<=1)return {d,t,cnt,last};
 }
 return {d,t,cnt,last,max};
}
const want={2:[23308,61],3:[15377,60],4:[12724,55],5:[11676,55],
 6:[11244,55],8:[10888,55],12:[10756,55],16:[10735,55]};
for(const [k,[queries,last]] of Object.entries(want)){
 const r=run(+k);
 if(r.t!==64||r.cnt!==queries||r.last!==last)throw Error(JSON.stringify(r));
}
~~~

Archive connections: [marked common witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) require the same intermediate copy; [retimed corridor guards](https://github.com/eliottcassidy2000/math/blob/11c9a2a6922985d9c5ca035abc301aa6203f8e1c/research/gilbreath-quartic-guard-placement-retiming-and-eleven-waiver-profile.md) motivate retiring an interior state once its future-facing edge is known; [the wall-free depth-64 replay](https://github.com/eliottcassidy2000/math/blob/640c45e9e3bc13b033f5bddfd0a49c961164e006/research/euler-gilbreath-wall-free-reset-at-depth-64.md) supplies the exact binary continuation criterion. The saved finite data are not an infinite prime-gap argument.
