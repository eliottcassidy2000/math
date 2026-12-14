# A physical 409-omission witness at the first broken Fermat rung

In the mixed-prime quotient bank, keep all small-prime slots and the twelve marked large-prime slots. At target distance 136672 (rung 26), **409–416** omissions are possible as lower and upper bounds on the optimum. The upper bound is [Gauss’s secondary-lag certificate](https://github.com/eliottcassidy2000/math/blob/61e5ea7389c5d18821693399aadfd60125f098ff/research/fermat_phase_mixed_staircase_secondary_lag_break_20261214.md). The lower bound here is 51 independent eight-slot packets plus zero, extending [Kaczynski’s exact rung 25](https://github.com/eliottcassidy2000/math/blob/f10e1285e473577b32973ae75d070fbc43715c90/research/fermat_phase_mixed_rung25_exact_packets_20261214.md). The max loads on lags 8, 12 and 28 are 176, 220 and 130; all three attain the target. This permits 68,335 incorrect replies and one erasure, or as many incorrect replies with no erasure. It is not a statement about the large-prime-only bank.

A packet closes after eight applications of multiplication by 4^8. Its contribution on any fixed lag is constant on the eight classes of starting index modulo 8. Thus the all-edge constraints can be recorded once per packet, rather than independently for every omitted slot. This packet construction does not force the residual optimum to come in blocks of eight: the first broken rung is precisely where named incomplete packets might matter.

```js
const p=274177,old=new Set([230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026]);const sq=new Uint8Array(p);
for(let j=0;j<p;j++)sq[j*j%p]=1;
const R=Array.from(sq,(_,k)=>{const x=(k+2)%p;return sq[(x*x%p+p-2)%p]});
const C=Array.from({length:64},(_,j)=>{let x=524288%p;while(j--)x=4*x%p;return x});
const bit=k=>C.map(c=>R[c*k%p]);
function packet(k,step){
 let x=k;
 const M=[];do{M.push(x);for(let t=0;t<step;t++)x=4*x%p;}while(x!==k);
 return M;
}

const dk=[0];for(let h=1,q=4;h<=32;h++,q=4*q%p){let s=0;for(let x=0,z=0;x<p;x++,z=(z+q)%p)s+=R[x]^R[z];dk.push(s);}

const reps=[257,1028,1070,1724,2388,3641,4112,4153,4280,4748,4961,8385,9552,11701,13735,13837,15550,16448,16612,17120,17163,18759,18992,20491,21630,22281,25377,25529,27584,30045,30387,31181,32974,37833,38971,41063,41605,42023,49106,52298,53740,53963,55025,55205,62162,62200,63037,67304,68480,76345,80202];
const S=reps.flatMap(x=>packet(x,8)), V=S.map(bit);
if(S.length!==408||new Set(S).size!==408||S.some(x=>!x||old.has(x)))throw Error("illegal slots");
let min=p;
for(let h=1;h<=32;h++){
 const L=new Uint16Array(64);
 for(const b of V)for(let j=0;j<64;j++)L[j]+=b[j]^b[(j+h)%64];
 const mx=Math.max(...L);
 if(({8:176,12:220,28:130})[h]!==undefined && ({8:176,12:220,28:130})[h]!==mx)throw Error("lag "+h);
 min=Math.min(min,dk[h]+(h%4?1211:0)-mx);
}
if(min!==136672)throw Error("distance "+min);
```
