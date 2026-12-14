# A weak rebound forces a second, stronger rebound in Hofstadter Q

For each row let T be the last occurrence of Q(T)≤h in the checked legal prefix through 128. If n>T is the first subsequent occurrence of Q(n)≤h in any legal prefix, then there is an index i with T<i<n−1, h+1≤Q(i)≤K, and Q(i+1)≥M:
```
 h    T    K    M
 8   14   10   23
 9   16   13   27
10   17   15   29
11   19   16   30
12   23   18   30
13   23   22   38
14   26   22   37
15   26   25   41
16   30   25   42
```
This raises all nine successor lower bounds of [Littlewood's two-sided gate](https://github.com/eliottcassidy2000/math/commit/8f3f741681a72455623c8c15f555a2fabe5f1192), without excluding any first return. It is a finite-prefix necessary condition toward [Erdős #422](https://www.erdosproblems.com/422), not an eventual theorem.

## Transfer the witness instead of requiring another row

Keep Littlewood's a,b,u,c,B,j,D,E, with u=Q(n−3), B=Q(c+1), j=n−2−u, Q(j)=n−b−B, D=j−Q(j) and E=j+1−Q(j+1). The two-sided test is
```
Q(E+1)+Q(D+2)>h,     h+1≤Q(j−1)≤E+Q(D+1).
```
The old test only needed the second upper bound to exceed h. **Now test it against the top K of the whole rebound band.** If the original rebound at c meets the new bound, keep it. Otherwise B<M. In every surviving ordinary case with c>T, the replay gives E+Q(D+1)≤K, so j−1 is itself in the original rebound band. Its immediate successor is the known Q(j)=n−b−B. Since n≥129, b≤30 and B≤41, it is at least 58>M. This creates a new witness at a different address. For c≤T the only early case in Littlewood's replay is at h=16 and (a,b,u,c,B)=(3,25,17,30,20); there the backward bound already forces Q(j−1)=17 and Q(j)≥84. All addresses j−1,j,j+2 being used lie after T and before n, by the finite u range.

## Replay for the strengthened finite bounds

```js
const q=[0,1,1];
for(let i=3;i<=128;i++){
 const a=i-q[i-1],b=i-q[i-2];
 if(Math.min(a,b)<1||Math.max(a,b)>=i)throw Error("legality");
 q[i]=q[a]+q[b];
}
const want=[[8,14,10,23],[9,16,13,27],[10,17,15,29],
 [11,19,16,30],[12,23,18,30],[13,23,22,38],[14,26,22,37],
 [15,26,25,41],[16,30,25,42]];
const table=[],early=[];
for(let h=8;h<=16;h++){
 const T=q.findLastIndex(x=>x<=h), W=[];
 for(let a=1;a<=T;a++)for(let b=2;b<=T;b++)if(q[a]+q[b]<=h)
 for(let u=h+1;u<=a+q[b-1]-1;u++)W.push([a,b,u,a+q[b-1]-u-1]);
 const U=Math.max(...W.map(z=>z[2])), K=U-1;
 if(129-3-U<=T)throw Error("offset");
 function cap(b,u,E,B,lower){
  const D=b+B-u-2;
  if(D<0)return false;
  if(D+2>=q.length||E+1>=q.length)throw Error("address");
  return q[E+1]+q[D+2]>h&&E+q[D+1]>lower;
 }
 let M=0;
 for(let B=1;B<=42;B++)
  if(W.some(([a,b,u,E])=>u>=h+2&&cap(b,u,E,B,K))){M=B;break;}
 for(const [a,b,u,E] of W)for(let c=1;c<=T;c++){
  const v=u-q[c];
  if(v<1||(v<=h&&!q.slice(2,T+1).includes(v)))continue;
  if(cap(b,u,E,q[c+1],h))early.push([h,a,b,u,c,q[c+1]]);
 }
 if(!M||129-T-(M-1)<M)throw Error("size");
 table.push([h,T,K,M]);
}
if(JSON.stringify(table)!==JSON.stringify(want))throw Error("table");
if(JSON.stringify(early)!=="[[16,3,25,17,30,20]]"||q[27]!==16)throw Error("early");
```

This is a different use of the marked diagonal identity than the [equality row constraints](https://github.com/eliottcassidy2000/math/commit/8d959127dd12c117b193017795953213341941ad): it promotes the bounded predecessor itself to the new rebound witness. The analogous operation in the [Erdős #151 clean-shadow proof](https://github.com/eliottcassidy2000/math/commit/5837acad64de977f59e1e7d0585547f3d8e87afc) is to transfer an obstruction to the receiving center while keeping the identity of the charged object. The counting arguments are not interchangeable.
