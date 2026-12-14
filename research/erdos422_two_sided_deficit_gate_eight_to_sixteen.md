# Two-sided deficit gates for Hofstadter Q thresholds 8 through 16

For each threshold h below, let T be the last index in the checked prefix through 128 with Q(T)≤h. Suppose n>T is the first later value at most h in any legal prefix. Then **an earlier term strictly above h, after T, must have a large immediate successor**. Here are necessary bounds on that earlier pair:
    
| h | T | Earlier value | Its successor is at least |
|---:|---:|---:|---:|
| 8 | 14 | 9–10 | 20 |
| 9 | 16 | 10–13 | 19 |
| 10 | 17 | 11–15 | 23 |
| 11 | 19 | 12–16 | 23 |
| 12 | 23 | 13–18 | 22 |
| 13 | 23 | 14–22 | 24 |
| 14 | 26 | 15–22 | 25 |
| 15 | 26 | 16–25 | 20 |
| 16 | 30 | 17–25 | 25 |

These gates only constrain first returns; they do not show that returns are absent. For h=8 they strengthen the successor bound 17 in the [four-row gate](https://github.com/eliottcassidy2000/math/blob/4bd6c00178448809b3c5312a4085b03d47e77187/research/erdos422_first_late_eight_four_row_gate.md).

## A shifted pair constrains both sides

Use the notation of the four-row gate: a,b are the addresses at n, u=Q(n−3), c is the first address at n−3, B=Q(c+1), j=n−2−u. The offsets at j and j+1 are
```
D=j−Q(j)=b+B−u−2,    E=j+1−Q(j+1)=a+Q(b−1)−u−1.
```
Legality gives D,E≥0. The forward read from that pair is Q(j+2)=Q(E+1)+Q(D+2). The additional test uses the recurrence *at* j+1: its first address is D+1, and its second is j+1−Q(j−1). Bounding the latter value by its address gives
```
Q(j−1) ≤ E+Q(D+1).
```
This is the [old backward saturation constraint](https://github.com/eliottcassidy2000/math/commit/d2e681471e09822ef8cc5ab6eace2f05d8f8b275) with the deficit retained, not set to zero. With n≥129 and the finite bound u≤26 for these thresholds, both j−1 and j+2 are after T and before n. Hence **both** Q(E+1)+Q(D+2) and E+Q(D+1) must exceed h.

All a,b lie in the prefix through T since their positive values sum to at most h, and b≥2. Consequently the pair-list bounds u and E. If c≤T, compute Q(c), B directly; its other parent address at n−3 is at least 2 and has value u−Q(c). If that value is at most h it too must have an occurrence through T. The two-sided tests kill every such early c except one at h=16. If c>T, then Q(c)>h and Q(c)≤u−1; the smallest B not excluded by the two-sided tests gives the corresponding lower bound in the table.

The lone h=16 exception is (a,b,u,c,B)=(3,25,17,30,20). Here E=1 and D=26. The backward bound gives Q(j−1)≤1+Q(27)=17, hence equality as the first return is still ahead. Its successor is Q(j)=n−45, at least 84, so the table's claim holds in this branch as well, with the marked pair at a different address.

## Exact finite certificate

```js
const q=[0,1,1];
for(let i=3;i<=128;i++){
 const a=i-q[i-1],b=i-q[i-2];
 if(Math.min(a,b)<1||Math.max(a,b)>=i)throw Error("legality");
 q[i]=q[a]+q[b];
}
const table=[],exceptions=[];
for(let h=8;h<=16;h++){
 const T=q.findLastIndex(x=>x<=h);
 let U=0,minB=50;
 for(let a=1;a<=T;a++)for(let b=2;b<=T;b++)if(q[a]+q[b]<=h)
  for(let u=h+1;u<=a+q[b-1]-1;u++){
   const E=a+q[b-1]-1-u;
   U=Math.max(U,u);
   function admits(B){
    const D=b+B-u-2;
    if(D<0)return false;
    if(D+2>128||E+1>128)throw Error("unread address");
    return q[E+1]+q[D+2]>h && E+q[D+1]>h;
   }
   for(let c=1;c<=T;c++){
    const v=u-q[c];
    if(v<1||(v<=h&&!q.slice(2,T+1).includes(v)))continue;
    if(admits(q[c+1]))exceptions.push([h,a,b,u,c,q[c+1]]);
   }
   if(u>=h+2)for(let B=1;B<minB;B++)if(admits(B)){minB=B;break;}
  }
 if(129-U-3<=T||minB===50)throw Error("prefix scale");
 table.push([h,T,U-1,minB]);
}
if(JSON.stringify(table)!=="[[8,14,10,20],[9,16,13,19],[10,17,15,23],[11,19,16,23],[12,23,18,22],[13,23,22,24],[14,26,22,25],[15,26,25,20],[16,30,25,25]]")throw Error("table");
if(JSON.stringify(exceptions)!=="[[16,3,25,17,30,20]]"||q[27]!==16)throw Error("exception");
```
