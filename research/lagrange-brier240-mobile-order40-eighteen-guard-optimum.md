# Moving the redundant order-40 guard makes an 18-prime Brier cover

**FINITE-EXACT, fixed-bank minimum.** In the [19-guard fixed-phase result](https://github.com/eliottcassidy2000/math/blob/38fa2ed7d7ba18f46363f742c69eea85ea4b6b20/research/brier240-fixed-template-global-nineteen-guard-optimum.md), the guard 61681 was removable. It is more useful *moved*. Hold the other fourteen old phases fixed whenever their prime is retained; permit deletions and arbitrary phase choices for 61681 and the six period-240 candidates. The optimum is **18**, and there are exactly **four** assignments at that size. All retain the fourteen fixed rows. No claim is made for independently movable old phases or unrestricted Brier numbers.

## Same-sign seam in the CRT board

In a row (d,r), the guard hits e=r mod d on the minus sheet and e=r+d/2 mod d on the plus sheet. Give 61681 order 40 and **minus phase 18**, hence plus phase 38. This one guard hits both plus holes, 78 and 198, because 120 is divisible by 40. Removing its old phase (minus 7) opens four additional minus cells 47,87,167,207; all lie in the already-used lane 7 mod 8. The old forced three-guard kit still fills the enlarged fourteen-cell minus set. If the order-16 phase is 7, use phases 15 and 47 on the two named order-48 primes, in either order. If it is 15, use phases 23 and 39, again in either order. Thus the repair uses only 257,97,673 as genuinely added primes. The order-80 and order-240 rows could not pay both plus holes with one phase because their orders do not divide 120.

The least odd representative within these four progressions is
`197474480954973193226374207403259504324313`
with modulus
`2973432870367815856860212156860722902606370`.
It uses phases 7,15,47 on 257,97,673 respectively. The representative exceeds every covering prime, so the divisors of both k·2^e±1 are proper. Every positive member of its progression has that property. All four assignments protect **28** exponents against losing any single guard on either sign, in two 28-element masks with 24 common exponents. This improves the 24/26 values of the [fixed-template 19-row masks](https://github.com/eliottcassidy2000/math/blob/e0a10ce1130c9465932f418ef9196890e2e20a0a/research/euler-brier240-joint-erasure-six-masks.md), not their worst-case guarantee on *every* exponent.

## Exact optimum and replay

For each deletion subset of fixed rows, form the uncovered signed-cell mask H. The sum of the largest remaining per-prime hit capacities (respecting the number of slots left) bounds possible coverage. Of 1,471 boards at budget 17, only five clear that bound; all fail in 137 branches including roots. At budget 18, only twelve of 470 clear it, and only the undeleted board succeeds. For each fixed board one may discard proper submasks within an individual guard: replacing a phase with a larger hit mask costs the same and keeps that guard distinct. Then branch on a required cell with minimum remaining options; any solution must choose one of those options. For counting actual assignments, bring back every phase, not just maximal masks, and deduplicate the order of choices. An 18-guard completion necessarily needs every one of its four movable rows, by the failed budget-17 audit.

```js
const A=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]];
const B=[[257,16],[97,48],[673,48],[4278255361,80],[394783681,240],[46908728641,240],[61681,40]];
const Z=(1n<<480n)-1n, mod=(v,m)=>(v%m+m)%m;
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
function mask(d,r,s){let z=0n;for(let e=0;e<240;e++){if(e%d===r)z|=1n<<BigInt(e);if(e%d===s)z|=1n<<BigInt(240+e);}return z;}
const old=A.map(a=>mask(...a.slice(1))), bank=B.map(([p,d])=>Array.from({length:d},(_,r)=>mask(d,r,(r+d/2)%d)));
function audit(L){
 let boards=0,calls=0,trials=0,found=[];
 for(let m=0;m<1<<A.length;m++){
   let left=L-(A.length-pc(BigInt(m)));if(left<0||left>7)continue;trials++;
   const H=Z^old.reduce((z,x,i)=>m>>i&1?z:z|x,0n);
   const Q=bank.map(X=>{let U=[...new Set(X.map(x=>x&H))];return U.filter(x=>x&&!U.some(y=>x!==y&&(x&y)===x));});
   const cap=(u,v,k)=>Q.map((X,i)=>v>>i&1?Math.max(0,...X.map(x=>pc(x&u))):0).sort((a,b)=>b-a).slice(0,k).reduce((a,b)=>a+b,0);
   if(cap(H,127,left)<pc(H))continue;boards++;
   const memo=new Set;
   function go(u,v,k){calls++;if(!u)return true;if(!k||cap(u,v,k)<pc(u))return false;
     let key=[u,v,k].join();if(memo.has(key))return false;
     let best=null;
     for(let w=u;w;w&=w-1n){let b=w&-w,P=[];
       for(let j=0;j<7;j++)if(v>>j&1)for(const x of Q[j])if(x&b)P.push([j,x]);
       if(best===null||P.length<best.length)best=P;if(!best.length)break;}
     for(const [j,x] of best)if(go(u&~x,v^(1<<j),k-1))return true;
     memo.add(key);return false;
   }
   if(go(H,127,left))found.push(m);
 }
 return [trials,boards,calls,found];
}
const a17=audit(17),a18=audit(18);
if(JSON.stringify(a17)!=="[1471,5,137,[]]"||JSON.stringify(a18)!=="[470,12,916,[0]]")throw Error("audit");
const H=Z^old.reduce((s,x)=>s|x,0n), solutions=new Map();
function exact(u,v,rows){if(!u){const R=[...rows].sort((a,b)=>a[0]-b[0]);solutions.set(JSON.stringify(R),R);return;}
 if(rows.length===4)return;const b=u&-u;
 for(let j=0;j<7;j++)if(!(v>>j&1))for(let r=0;r<bank[j].length;r++)if(bank[j][r]&b)exact(u&~bank[j][r],v|(1<<j),[...rows,[j,r]]);
}
exact(H,0,[]);
if(solutions.size!==4)throw Error("classification");
const inv=(a,p)=>{let r=a,s=p,u=1n,v=0n;while(s){let q=r/s;[r,s]=[s,r%s];[u,v]=[v,u-q*v];}if(r!==1n)throw Error("inverse");return mod(u,p);};
let least=null,M0=null;
for(const sol of solutions.values()){
 let rows=A.concat(sol.map(([j,r])=>{let [p,d]=B[j];return [p,d,r,(r+d/2)%d];}));
 let k=1n,M=2n;
 for(const [pp,d,r,s] of rows){const p=BigInt(pp),x=mod((r===null?-1n:1n)*inv((1n<<BigInt(r??s))%p,p),p);k+=M*mod((x-k)*inv(M%p,p),p);M*=p;}
 if(k<=BigInt(Math.max(...rows.map(x=>x[0]))))throw Error("properness");
 const hits=(s,e)=>rows.filter(x=>e%x[1]===x[2+s]).length;
 const robust=Array.from({length:240},(_,e)=>e).filter(e=>hits(0,e)>=2&&hits(1,e)>=2).length;
 if(robust!==28)throw Error("joint erasure");
 if(least===null||k<least){least=k;M0=M;}
}
if(least!==197474480954973193226374207403259504324313n||M0!==2973432870367815856860212156860722902606370n)throw Error("CRT");
```

The prior [marked-clock concept](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cinquefoil-frobenius-clock-and-marked-contact.md) distinguishes a translated provider from an increased period. Here that distinction changes the optimum: a smaller-order rail already in the base can cross a lifted seam that the apparently more powerful high-order rails cannot. The same label becomes either redundant or essential depending on its phase; the bare full-coverage topology cannot see the change.
