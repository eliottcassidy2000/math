# All even gaps from the split Brier covering, without an extra modulus

The [twin-obstinate CRT gluing](https://github.com/eliottcassidy2000/math/blob/48ef4186e3bb8f9622676e01ad9d78bab9cd7c99/research/erdos-brier240-twin-obstinate-gluing.md) keeps the two exponent origins fixed. Allow the origins to move **independently**. The very same 19-prime inventories then give pairs at **every positive even separation h**, including h divisible by six. Both N and N+h have composite absolute difference from every power of two with positive exponent. No extra modulus is needed.

## The gluing and equality check

Write A for the seven-prime minus sub-bank and B for the thirteen-prime plus sub-bank of a reduced template. Their sole common prime is 3. Assign N+h≡2^(r_p+t_A) mod p on A, and N≡2^(s_p+t_B) mod p on B. Translations of exponent classes preserve coverage of the exponent axis. At 3, the residue on either bank can be 1 or 2 by choosing the shift parity. To glue, choose residues b for N and a for N+h with a−b≡h mod 3. For h≡0 these residues may be equal; for either nonzero difference use the appropriate ordered pair. Odd N is possible precisely when h is even. All other constraints have distinct prime moduli.

For each one-sided chart we checked **every exponent translation** and **both equality signs**. For a target residue chart T, test whether T≡2^e±q simultaneously at every prime on its side, for e modulo 240 and q any prime guard. There is no such equality in any of the 48 marked banks under any of the 240 shifts. Thus the known divisor is proper even in absolute value (once T>1); ±1 cannot be divisible by any guard, and zero is impossible for odd T and positive exponent. This check depends only on the chart for T, not on h. In particular there is no extra proper-divisor condition for nonzero even h in the old two congruence classes either.

The distinct CRT classes in the fixed ordering (B on the lower target, A on the upper) number **34,560** when h≡0 mod 3, and **17,280** for each nonzero residue. These count distinct (modulus,residue) progressions, not disjoint sets of integers across different moduli. For example one progression for gap six is
```
N = 78142316631700283887476226619381303062754891680101823553
M = 81420286716504233181663290937363683460661484001683589570
```
with arbitrary nonnegative multiples of M added to N. This is not a claim about adjacent prime pairs or about three consecutive odd targets; the latter still meet the residue zero mod 3 somewhere.

## Exact replay

```js
const templates=(()=>{

const old=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61681,40,7,27],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]],N=240;
const p=[257,97,673,4278255361,394783681,46908728641],D=[16,48,48,80,240,240];

const mod=(a,p)=>(a%p+p)%p;
function p2(n,p){let z=1n,a=2n,b=BigInt(n),m=BigInt(p);for(;b;b>>=1n,a=a*a%m)if(b&1n)z=z*a%m;return Number(z);}
const templates=[];
for(const [r16,A,B] of [[7,15,47],[15,23,39]])for(const [u,v] of [[A,B],[B,A]])for(let i=3;i<6;i++)for(let j=3;j<6;j++)if(i!==j){
 let row=old.filter(q=>q[0]!==61681).concat([[p[0],D[0],r16,(r16+8)%16],[p[1],D[1],u,(u+24)%48],[p[2],D[2],v,(v+24)%48],
 [p[i],D[i],(78+D[i]/2)%D[i],78%D[i]],[p[j],D[j],(198+D[j]/2)%D[j],198%D[j]]]);
 const rails=[];
 for(let s=0;s<2;s++){
  const ex=new Set();
  for(let e=0;e<240;e++){let h=row.filter(x=>e%x[1]===x[2+s]);if(h.length===1)ex.add(h[0]);}
  const Q=[...ex].map(a=>[a[0],a[1],a[2+s]]);
  if(Q.length!==[7,13][s]||!Array.from({length:240},(_,i)=>i).every(e=>Q.some(([,d,r])=>e%d===r)))throw Error("rail");
  let ok=[]; 
  const PW=Q.map(([p,d])=>Array.from({length:d},(_,i)=>p2(i,p)));
  for(let t=0;t<240;t++){
   const K=Q.map(([p,d,r],j)=>PW[j][(r+t)%d]);
   let E=[];
   for(let i=0;i<240;i++)for(const [w] of Q)for(const sg of [-1,1])if(Q.every(([p,d],j)=>mod(PW[j][i%d]+sg*w,p)===K[j]))E.push([i,w,sg]);
   if(!E.length)ok.push(t);
  }
  rails.push({Q,ok});
 }
 templates.push(rails);
}
return templates;
})();
if(templates.length!==24||templates.some(Q=>Q.some(Z=>Z.ok.length!==240)))throw Error("equality");
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function charts(rail){
 const A=rail.Q.slice().sort((a,b)=>a[0]-b[0]);
 const M=A.reduce((a,[p,d])=>a*d/gcd(a,d),1);
 return Array.from({length:M},(_,t)=>({res:(A.find(a=>a[0]===3)[2]+t)%2+1,
  key:A.map(([p,d,r])=>p+":"+((r+t)%d)).join(",")}));
}
const keys=[new Set(),new Set(),new Set()];
for(const [A,B] of templates)for(const a of charts(A))for(const b of charts(B))
 keys[(3+a.res-b.res)%3].add(b.key+"|"+a.key);
if(keys.map(k=>k.size).join()!=="34560,17280,17280")throw Error("CRT count");
```

The key distinction from a shared global translation is that the two target integers do not have to be the same lift: they share exactly one comparison, their prescribed difference mod 3. This is the finite counterpart of preserving the right overlap record instead of tying all local gauges together.
