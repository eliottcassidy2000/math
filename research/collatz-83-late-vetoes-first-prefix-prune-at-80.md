# Both late length-83 vetoes can prune at prefix depth 80

On the [two residual landing-4 tapes](https://github.com/eliottcassidy2000/math/blob/8b5e43dd0ca7ce2b49c961506814727a0d66f2ff/research/heraclitus_collatz_third_square_join_exclusion_83_whole_initial_ascent.md), combine the [short ternary carry](https://github.com/eliottcassidy2000/math/blob/21fce16f09235e49cf9843fd1248a50dae4cd3a2/research/collatz-83-late-veto-truncated-ternary-carry-compiler.md) with a suffix test. Fix full length 83 and final odd count 54. On both words the cited late prime rejects **the entire subtree from prefix depth 80**, with three moves still unread. Initial phase fixing and endpoint failure are different events:

| Prime | Prefix with eventual phase set already fixed | Odd moves there | Raw ternary mark | First prefix whose entire relaxed suffix is rejected |
|--:|--:|--:|--:|--:|
| 82241 | 46 | 27 | 22 mod 81 | 80 |
| 139969 | 53 | 31 | 3307 mod 6561 | 80 |

The phase sets at those prefixes are exactly the four and two nominal-group phases reported in the terminal audit. Any continuation can only add constraints, so those phase sets overestimate every descendant. At depth 79, allowing all 4-bit suffixes that finish with 54 odd moves still leaves a square hit: the first word admits suffix 0010 and residue 49340 at phase 13402, and the second admits 1110 and residue 90966 at phase 46741. Thus depth 80 is sharp for this single-prime relaxed check. These alternative suffixes need not be legal integers and do not certify another word.

## Proof and scanner rule

If the prefix has length l, h odd inverses and carry c, its ternary legality implies 27·2^l B+16c≡0 mod 3^h. Here B is the original forward seed parameter, B≡R mod 3^20. Solve for it modulo 3^(h−3) by dividing the factor 27, then use P B=8·3^20 q²+K to read q² modulo 3^(h−23). This gives the table at h=27 and 31. The existing exact phase lift then intersects with the original integrality and dyadic exponent marks.

The carry updates are c↦2c for E, and c↦2c−3^h for O. At fixed final odd count, the terminal endpoint read is affine in the final carry. For a prefix restrict the allowed terminal residues by a backward recurrence on (l,h): a carry is allowed if either one-step image is allowed at its child, omitting children with impossible final odd count. Terminal residues are those having a square at one of the allowed phases. This is safe even while relaxing all extra ternary and height constraints after the cut. Equivalently, at depth 79 and 80 inspect at most 16 and 8 strings respectively, as in this replay. If the check fails at 80 and has a surviving relaxed completion at 79, no earlier prefix can fail the same relaxed test on this path. No global scanner speedup or wider inverse cap is asserted.

## Replay

Use the two JSON rows from the width-83 source if desired; the minimal inputs needed here are:
```js
const rows=[{"t":[4,83,54,"-1013430850948736385620396616","00111000111111100001101101101101101011110001011100111011011111111111111011001111000",7,"1831170876118841513377068579","-1420479009970016803453127799"],"F":"13728288102598653089084762463260389296","A":"51079184371333440088275164418915489432","B":"-166768661208745275374069499403009994472"},{"t":[4,83,54,"-329661329354970509162689425","00111010111111000000100011010110111010111101011101011111111111110101101101011010111",7,"1831170876118841513377068579","-736709488376250926995420608"],"F":"13728288102598653089084762463260389296","A":"51079184371333440088275164418915489432","B":"-5340846191722606774019764652577861528"}];
const v_mod=(v,n)=>(v%n+n)%n;
const v_mul=([u,v],[x,y],p)=>[v_mod(u*x+6n*v*y,p),v_mod(u*y+v*x,p)];
const v_pow=(b,e,p)=>{let z=[1n,0n];for(;e;e>>=1n,b=v_mul(b,b,p))if(e&1n)z=v_mul(z,b,p);return z;};
const v_U=[5n,2n],v_S=[1n,1n];
function v_ballot(x,h){
 const M=3n**BigInt(h),W=v_pow(v_U,6n,M);let rows=[];
 for(let r=0;r<6;r++){
  let z=v_mul(v_S,v_pow(v_U,BigInt(r),M),M),base=r%3===2?3:2,q=3n**BigInt(Math.min(base,h));
  if(v_mod(z[1]*z[1]-x,q))continue;
  let n=BigInt(r),d=6n,v_J=W;
  for(let i=base;i<h;i++){
   q*=3n;
   const z1=v_mul(z,v_J,M),cand=[z,z1,v_mul(z1,v_J,M)];
   const a=cand.findIndex(v=>!v_mod(v[1]*v[1]-x,q));
   if(a<0)throw Error("nonunique lift");
   z=cand[a];n+=BigInt(a)*d;d*=3n;v_J=v_pow(v_J,3n,M);
  }
  rows.push([n,d]);
 }
 return rows;
}
const v_P=14755320499n,v_J=3n**20n,v_K=92064214136n,v_R=2944409909n;
const v_E=[4920977179n,13043710528n,5666050279n,12298637428n];
const v_ES=[23573n,64920n,89109n,130456n];
const v_gcd=(a,b)=>b?v_gcd(b,a%b):a;
const v_inv=(a,m)=>{let b=m,u=1n,v=0n;for(a=v_mod(a,m);b;){const q=a/b;[a,b]=[b,a%b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error('v_inv');return v_mod(u,m);};
function v_classes(t){
 const [j,l,h,c,w,k,caa,coo]=t, ca=BigInt(caa),co=BigInt(coo), H=3n**BigInt(h),D=2n**BigInt(j),g=BigInt(2*Math.floor(j/3)+j%3),Q=3n**(BigInt(h)-g-20n);
 const dt=v_J*3n**g;if((ca*v_R+D*co)%dt)throw Error('census');
 const z=v_mod(-(ca*v_R+D*co)/dt*v_inv(ca/3n**g,Q),Q);
 const x=v_mod(((v_P*v_R-v_K)/v_J+v_P*z)*v_inv(8n,Q),Q);
 return [D*H*v_P,8n*v_J*ca,ca*v_K+D*co*v_P,v_ballot(x,Number(BigInt(h)-g-20n)),x.toString(),Q.toString()];
}




const P=14755320499n,J=3n**20n,R=2944409909n,K=92064214136n,E=[4920977179n,13043710528n,5666050279n,12298637428n],S=[23573n,64920n,89109n,130456n];
const G=(a,b)=>b?G(b,a%b):a;
const same=(a,m,b,n)=>(a-b)%G(m,n)===0n;
function pref(w){let c=-14n,h=0,B=[{l:1,c,h}];for(let l=2;l<=w.length;l++){c*=2n;if(w[l-1]==="1"){c-=3n**BigInt(h);h++;}B.push({l,c,h});}return B;}
function raw({l,c,h},n=h-23){
 const Q=3n**BigInt(n),M=Q*J;
 const b=v_mod(-16n*(c/27n)*v_inv(2n**BigInt(l),M),M);
 if(c%27n||(b-R)%J)throw Error("not legal");
 return v_mod(((P*R-K)/J+P*((b-R)/J))*v_inv(8n,Q),Q);
}

function audit(r,p,d,f,ell){
 const W=r.t[4],N=83,H=54,P0=BigInt(p),F=BigInt(r.F),A=BigInt(r.A),B=BigInt(r.B),co0=BigInt(r.t.at(-1)),pp=pref(W);
 const phase=v_ballot(raw(pp[f-1]),pp[f-1].h-23),full=v_classes(r.t)[3],b2=[];
 let x=1,y=1;for(let e=0;e<d;e++){b2.push(BigInt(y*y%p));[x,y]=[(5*x+12*y)%p,(2*x+5*y)%p];}
 function compatible(C){
   return b2.flatMap((_,i)=>{
    const e=BigInt(i),m=BigInt(d);
    return C.some(([q,n])=>same(e,m,q,n)&&E.some(a=>same(e,m,a,P-1n)&&same(q,n,a,P-1n)&&S.some(b=>same(e,m,b,131072n)&&same(q,n,b,131072n)&&same(a,P-1n,b,131072n))))?[i]:[];
   });
 }
 const C=compatible(phase),T=compatible(full);if(C.join()!==T.join())throw Error('phase early');
 const sq=new Set(Array.from({length:p},(_,e)=>String(BigInt(e)**2n%P0)));
 function suffixes({l,c,h}){
   const ans=[];
   for(let i=0;i<2**(N-l);i++){
    const w=i.toString(2).padStart(N-l,'0');let g=h,a=c;
    for(const x of w){a*=2n;if(x==='1'){a-=3n**BigInt(g);g++;}}
    if(g!==H)continue;
    const t=a-7n*3n**BigInt(H);
    for(const e of C){const v=v_mod(F*(A*b2[e]+B+16n*P*(t-co0)),P0);if(sq.has(String(v)))ans.push([w,e,String(v)]);}
   }
   return ans;
 }
 const earlier=suffixes(pp[ell-2]),last=suffixes(pp[ell-1]);
 if(!earlier.length||last.length)throw Error('sharp suffix cutoff');
 return {p,early:[f,pp[f-1].h,String(raw(pp[f-1]))],C,cut:ell,earlier,last};
}

const a=audit(rows[0],82241,82242,46,80),b=audit(rows[1],139969,139968,53,80);
if(a.C.join()!=="13402,15103,54523,56224"||b.C.join()!=="46741,136408"||a.earlier.length!==8||b.earlier.length!==4)throw Error("ledger");
```
