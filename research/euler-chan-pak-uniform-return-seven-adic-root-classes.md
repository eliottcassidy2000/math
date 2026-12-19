# Nine seven-adic root classes in the interval–interval uniform return

The [tribonacci recurrence](https://github.com/eliottcassidy2000/math/blob/5e318b87f94330640f6bc694e6b7179b784f587d/research/chan-pak-uniform-return-rational-tribonacci-growth.md) lets us count the exact additional factors of seven beyond the two independent orbit rotations. Use interval type on both seven-orbits and put (f_s=H(T_s)/49), for s≥2. For every k≥2 there are **exactly nine** residue classes mod (48·7^{k−1}) on which 7^k divides f_s. Each comes by a unique lift from a simple mod-seven root class. Three other root classes die immediately modulo 49. The natural density for 7^k∣f_s is therefore (9/(48·7^{k−1})) for k≥2; no primality claim is involved.

## Marked recurrence

Use the companion state (v_s=(f_s,f_{s+1},f_{s+2},f_{s+3})^T) and the transition (T(x,y,z,w)=(y,z,w,2w−x)). This applies from s=2 onward. Direct matrix arithmetic modulo 49 gives
```
T^48 ≡ I+7A  (mod 49),   A=[[1,6,4,3],[4,1,6,3],[4,4,1,5],[2,4,4,4]] mod 7.
```
Start at (v_2=(3982769,4678569,9326513,17987851)^T/49). In a complete window of 48 states, the zero residues of f_s modulo seven are
```
s mod 48:    4 11 14 15 20 27 30 31 36 43 46 47
first read:  3  5  0  2  5  6  0  1  6  3  0  4
```
The second row is the first coordinate of (A v_s) modulo seven, i.e. the marked change per 48-step increment after removing one factor of seven. For the three zero entries the actual residues f_s mod 49 are 7,28,14, respectively. Those three classes therefore never lift. These statements can be checked directly from the following small replay:
```js
const T=[[0,1,0,0],[0,0,1,0],[0,0,0,1],[48,0,0,2]];
const mul=(a,b)=>a.map(row=>b[0].map((_,j)=>row.reduce((v,r,i)=>v+r*b[i][j],0)%49));
let P=T.map((r,i)=>r.map((_,j)=>+(i===j)));
for(let k=0;k<48;k++)P=mul(P,T);
const A=P.map((r,i)=>r.map((x,j)=>((x-+(i===j)+49)%49)/7));
if(A.map(r=>r.join()).join(";")!=="1,6,4,3;4,1,6,3;4,4,1,5;2,4,4,4")throw Error("matrix");
let v=[3982769,4678569,9326513,17987851].map(x=>x/49%49),rows=[];
for(let s=2;s<50;s++){
 if(v[0]%7===0)rows.push([s%48,A[0].reduce((a,x,i)=>a+x*v[i],0)%7,v[0]]);
 v=[v[1],v[2],v[3],(2*v[3]-v[0]+49)%49];
}
if(rows.map(x=>x[0]).join()!=="4,11,14,15,20,27,30,31,36,43,46,47"||
   rows.map(x=>x[1]).join()!=="3,5,0,2,5,6,0,1,6,3,0,4"||
   rows.filter(x=>!x[1]).map(x=>x[2]).join()!=="7,28,14")throw Error("roots");
```

## Infinite lifting

Write (T^{48}=I+7\widetilde A). The binomial theorem gives (T^{48·7^r}≡I+7^{r+1}\widetilde A\pmod {7^{r+2}}) for r≥0. Thus modulo one extra digit, each of the seven subphases of a current root class has first read (f_s+t 7^{r+1}(A v_s)_1), with t=0,…,6 and subphase spacing (48·7^r). The derivative read stays unchanged mod seven because (T^{48}≡I\bmod 7). It is a unit on each of the nine starting classes, so exactly one subphase survives at each new precision. In the other three classes the mod-49 residue never changes. This proves the class and density formulas at every precision, not just those tested in the replay.
