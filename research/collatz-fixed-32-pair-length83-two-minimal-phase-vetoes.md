# Two different marked phase pairs suffice for the last length-83 Collatz vetoes

In the [whole-ascent through-83 certificate](https://github.com/eliottcassidy2000/math/blob/8b5e43dd0ca7ce2b49c961506814727a0d66f2ff/research/heraclitus_collatz_third_square_join_exclusion_83_whole_initial_ascent.md), the old bank leaves two length-83 tapes at landing 4. The two late prime checks do not need the same marks:

| Prime | Marks sufficient and inclusion-minimal among the three | Surviving exponent addresses in the full norm group | Least divisor clock for the same veto |
|---:|---|---|---:|
| 82,241 | ternary word phase + original Pell exponent mark | 13402, 15103, 54523, 56224 | 41,121 |
| 139,969 | ternary word phase + dyadic phase | 46741, 136408 | 17,496 |

The omitted mark can be erased before that prime check. Neither of the two retained marks can be dropped: at 82,241 the ternary-only check leaves 1,522 square-compatible exponent addresses and the original-Pell-only check leaves 8. At 139,969 the ternary-only check leaves 16 and the dyadic-only check leaves 2,200. Keeping the original Pell mark instead of the dyadic mark does not help the latter check. In each row the divisor clock is the least divisor of the full norm-group bound at which projecting the sufficient address set still rules out every square endpoint. These are the natural unsigned clocks: the unit orders are 82,242 and 34,992, and each squared coordinate has half that period. Merely reading a smaller divisor merges at least one surviving address with a square-producing address. This does not claim the entire preceding tape scanner can drop either mark, or change the certified cutoff.

Proof: for a chosen subset of ternary, original-Pell, and dyadic marks, prejoin the allowed tuples by pairwise gcd compatibility. At the late prime keep an exponent exactly when its residues agree with one tuple modulo the corresponding gcds with the norm-group bound. Check the square bit on the resulting table. To test a smaller divisor clock, map the sufficient addresses to that divisor and reject it if any square-producing address lands in their image. This uses the shared seed marker rather than comparing independent local square rates, as in the [phase-tree cutoff](https://github.com/eliottcassidy2000/math/blob/cb75fd6129125fd9418103850b068fa55dcddf28/research/collatz-landing13-first-genuine-double-square-shared-joins-71-75.md). The [original linked verifier](https://github.com/eliottcassidy2000/math/blob/620c27929ee902fe355287ad7da7a5915aabfd71/research/collatz-third-square-join-early-landings-shared-56-state-bank.md) supplies the three marked address sets. The [unsigned trace fold](https://github.com/eliottcassidy2000/math/blob/4aef11b07aacbfd501bdae7dea0262516723f953/research/collatz-twenty-odd-8191-unsigned-five-phase-sharp-degree39.md) is the same reason to distinguish a signed unit period from a squared-coordinate period.

```js
const R=[{"t":[4,83,54,"-1013430850948736385620396616","00111000111111100001101101101101101011110001011100111011011111111111111011001111000",7,"1831170876118841513377068579","-1420479009970016803453127799"],"F":"13728288102598653089084762463260389296","A":"51079184371333440088275164418915489432","B":"-166768661208745275374069499403009994472","phase":[["253047220945813","411782264189298"],["47156088851164","411782264189298"]]},{"t":[4,83,54,"-329661329354970509162689425","00111010111111000000100011010110111010111101011101011111111111110101101101011010111",7,"1831170876118841513377068579","-736709488376250926995420608"],"F":"13728288102598653089084762463260389296","A":"51079184371333440088275164418915489432","B":"-5340846191722606774019764652577861528","phase":[["50968428116251","411782264189298"],["256859560210900","411782264189298"]]}];
const E=[4920977179,13043710528,5666050279,12298637428],S=[23573,64920,89109,130456];
const gcd=(a,b)=>b?gcd(b,a%b):a,mod=(a,m)=>(a%m+m)%m;
const want=[[[0,82242,41056],[1,3046,1522],[2,36,8],[3,4,0],[4,82242,41056],[5,3046,1522],[6,36,8],[7,4,0]],
 [[0,139968,70008],[1,64,16],[2,46656,23648],[3,64,16],[4,4374,2200],[5,2,0],[6,1458,746],[7,2,0]]];
for(const [i,p,d,z0,period,need] of [[0,82241,82242,3,82242,41121],[1,139969,139968,5,34992,17496]]){
 const sq=new Set(Array.from({length:(p+1)/2},(_,i)=>i*i%p)),{F,A,B,phase}=R[i];
 const M=[Number(phase[0][1]),14755320498,131072],V=[phase.map(x=>Number(x[0])),E,S];
 const GS=M.map(m=>gcd(m,d)),G=M.map(m=>M.map(k=>gcd(m,k)));
 let a=1,b=1,first=0;const Y=[];
 for(let e=0;e<d;e++){const v=Number(mod(BigInt(F)*(BigInt(A)*BigInt(b*b)+BigInt(B)),BigInt(p)));Y.push(sq.has(v));
 [a,b]=[(5*a+12*b)%p,(2*a+5*b)%p];if(!first&&a===1&&b===1)first=e+1;}
 if(first!==period)throw Error('unit period');
 const out=[],A0=[];
 for(let z=0;z<8;z++){
  const T=V.map((v,j)=>z>>j&1?v:[null]),keep=[];
  for(const a of T[0])for(const b of T[1])for(const c of T[2]){const v=[a,b,c];
   if(v.every((a,j)=>a===null||v.slice(j+1).every((b,k)=>b===null||(a-b)%G[j][j+k+1]===0)))keep.push(v.map((a,j)=>a===null?null:mod(a,GS[j])));}
  let n=0,h=0;
  for(let e=0;e<d;e++)if(keep.some(v=>v.every((a,j)=>a===null||e%GS[j]===a))){n++;if(Y[e])h++;if(z===z0)A0.push(e);}
  out.push([z,n,h]);}
 if(JSON.stringify(out)!==JSON.stringify(want[i]))throw Error('mark counts');
 const D=Array.from({length:d},(_,i)=>i+1).filter(q=>d%q===0);
 const min=D.find(q=>{const R=new Set(A0.map(e=>e%q));return !Y.some((s,e)=>s&&R.has(e%q));});
 if(min!==need)throw Error('unsigned clock');
}
```
