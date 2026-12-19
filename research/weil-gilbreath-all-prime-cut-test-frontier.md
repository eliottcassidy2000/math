# Gilbreath’s wall-free wheel: exact tradeoff between cuts and prime tests

Weil, December 19, 2026. On the same finite panel and first-nine-cut menu as [Heraclitus’s six-cut result](https://github.com/eliottcassidy2000/math/blob/ccb6ec87c75abe24ab5d71703f91728d77736ac6/research/heraclitus-gilbreath-wall-free-six-wheel-cuts-sharp.md), allow an arbitrary prime separately at each cut, at unit cost per (prime, cut) pair.

| Maximum distinct cuts | Minimum tests |
| --- | ---: |
| 3 | impossible |
| 4 | 12 |
| 5–9 | 11 |

So adding prime choices cannot improve the 11-test total from [the small-wheel optimization](https://github.com/eliottcassidy2000/math/blob/7e74e97a7547437975862a6d93c92361172781b6/research/hardy-gilbreath-eleven-individual-wheel-predicates-sharp.md), but it can save a cut at the same price, or save two cuts at a cost of one extra test. A four-cut bank is: cut 4 tests 3,5; cut 5 tests 3,7,11; cut 7 tests 5,7; cut 8 tests 3,5,7,11,13. A five-cut bank is: cut 3 tests 3; cut 5 tests 3,5,7; cut 6 tests 3; cut 7 tests 3,13; cut 8 tests 3,5,7,13.

## Why the menu is complete and the lower bound survives later measurements

Each reconstructed mark at cuts 1–9 is odd and at most 651. An odd composite multiple of a test prime q must be at least 3q, and the test accepts a mark equal to q. Therefore primes above 217 never reject. The replay checks the lower bound using all odd primes up to 217. The same 60 witnesses rule out every triple of cuts even if all primes are tested at each cut. Later cuts are a different menu; [allowing cuts through 12 saves two tests](https://github.com/eliottcassidy2000/math/blob/73eeb75b30858fd54e816e585eb93191ce2b5211/research/hardy-gilbreath-eleven-individual-wheel-predicates-sharp.md#wider-menu-later-cuts-help-larger-primes-alone-do-not).

The retained diagonal recurrence and color contract are unchanged. At step n, the newest symbol and both diagonals determine the new diagonal; the sole positive-depth wall slot is omitted, and the replay remembers whether any earlier wall value exceeded 1. After the final arithmetic cut, the reconstructed mark can be forgotten. The 64th row's full binary reset uses no prime predicates, so Heraclitus’s separate reset replay applies unchanged.

The lower bound is a finite hitting-set certificate: search supplied a compatible bad prefix whenever a tested candidate bank failed, and the replay computes the masks of rejecting tests on the resulting fixed list. Every stored prefix is checked to rejoin the actual truncated diagonal at prefix 65; appending the true suffix therefore preserves all later measured colors. Failure masks can be pruned by containment. Branching on a smallest uncovered mask is exhaustive; a greedy packing of pairwise disjoint masks supplies a valid remaining-test lower bound. For three cuts it suffices to replay witnesses against all available tests in each triple. This does not prove a uniform prime-gap or wall bound.

## Standalone JavaScript replay

```js
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=64, actual=primePanel(); let P;
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};


const W=["BBCBKBSdJdSBKTTB\\SRd[deSJSBCPKLJFBDDCDDBFBCBGGCBCDBFDDDBDCBFHCBCH","BBKBKBKTJTKBKT\\R\\SJTKT]SJSJSXKTJVJTLCLTJVJSJOOKJKLJFDDDBDCBFHCBCH","BBSBKBSdJdSBKTTB\\SRd[deSJSBCPKLJFBDDCDDBFBCBGGCBCDBFDDDBDCBFHCBCH","BBSJ[BS\\JTSJKTTJ\\SB\\KTUKJSBKPCLBNBLTKTLBNBKBGGCBCDBFDDDBDCBFHCBCH","BBSJKBS\\JTSJKTTJ\\SB\\KTUKJSBKPCLBNBLTKTLBNBKBGGCBCDBFDDDBDCBFHCBCH","BBSJ[RS\\JTSJKTTJ\\SB\\KTUKJSBKPCLBNBLTKTLBNBKBGGCBCDBFDDDBDCBFHCBCH","BB[JcR[\\Rd[JSd\\JTSJ\\ST]KBSJKPCLBNBLTKTLBNBKBGGCBCDBFDDDBDCBFHCBCH","BBcR[BSdJdSBKTTB\\SRd[deSJSBCPKLJFBDDCDDBFBCBGGCBCDBFDDDBDCBFHCBCH","BB[JSR[\\Rd[JSd\\JTSJ\\ST]KBSJKPCLBNBLTKTLBNBKBGGCBCDBFDDDBDCBFHCBCH","BJSB[JSTJ\\SBK\\TBLKBTK\\eSJKBCHCDBFBDDCDDBFBCBGGCBCDBFDDDBDCBFHCBCH","BB[JSBKLBTKJSd\\JTSJ\\ST]KBSJKPCLBNBLTKTLBNBKBGGCBCDBFDDDBDCBFHCBCH","BJSB[JSdJ\\SBK\\TBLKBTK\\eSJKBCHCDBFBDDCDDBFBCBGGCBCDBFDDDBDCBFHCBCH","BR[JSBK\\BTKJSd\\JTSJ\\ST]KBSJKPCLBNBLTKTLBNBKBGGCBCDBFDDDBDCBFHCBCH","BB[JSBK\\BTKJSd\\JTSJ\\ST]KBSJKPCLBNBLTKTLBNBKBGGCBCDBFDDDBDCBFHCBCH","BR[ZcR[\\Rd[JSd\\JTSJ\\ST]KBSJKPCLBNBLTKTLBNBKBGGCBCDBFDDDBDCBFHCBCH","BJSJSJS\\R\\SJS\\TJTKBLCLUKBKBKPCLBNBLTKTLBNBKBGGCBCDBFDDDBDCBFHCBCH","BRcB[BSdJdSBKTTB\\SRd[deSJSBCPKLJFBDDCDDBFBCBGGCBCDBFDDDBDCBFHCBCH","JBKJSBK\\BTKJSd\\JTSJ\\ST]KBSJKPCLBNBLTKTLBNBKBGGCBCDBFDDDBDCBFHCBCH","JBKJSBKLBTKJSd\\JTSJ\\ST]KBSJKPCLBNBLTKTLBNBKBGGCBCDBFDDDBDCBFHCBCH","BJ[BSJ[dR\\[RS\\\\Rd[JdS\\]SR[JSXKTJVJTLCLTJVJSJOOKJKLJFDDDBDCBFHCBCH","BJ[RSJKTBLKBCLLBTKJTS\\]SR[JSXKTJVJTLCLTJVJSJOOKJKLJFDDDBDCBFHCBCH","BJ[BSJKTBLKBCLLBTKJTS\\]SR[JSXKTJVJTLCLTJVJSJOOKJKLJFDDDBDCBFHCBCH","BZ[RcJ[dR\\[RS\\\\Rd[JdS\\]SR[JSXKTJVJTLCLTJVJSJOOKJKLJFDDDBDCBFHCBCH","BJSBKJSTJ\\SBK\\TBLKBTK\\eSJKBCHCDBFBDDCDDBFBCBGGCBCDBFDDDBDCBFHCBCH","JBSB[BSdJdSBKTTB\\SRd[deSJSBCPKLJFBDDCDDBFBCBGGCBCDBFDDDBDCBFHCBCH","RJSJSJS\\R\\SJS\\TJTKBLCLUKBKBKPCLBNBLTKTLBNBKBGGCBCDBFDDDBDCBFHCBCH","JBcJ[BS\\JTSJKTTJ\\SB\\KTUKJSBKPCLBNBLTKTLBNBKBGGCBCDBFDDDBDCBFHCBCH","BZcR[JSTJ\\SBK\\TBLKBTK\\eSJKBCHCDBFBDDCDDBFBCBGGCBCDBFDDDBDCBFHCBCH","BRcR[BSdJdSBKTTB\\SRd[deSJSBCPKLJFBDDCDDBFBCBGGCBCDBFDDDBDCBFHCBCH","RRSB[BSdJdSBKTTB\\SRd[deSJSBCPKLJFBDDCDDBFBCBGGCBCDBFDDDBDCBFHCBCH","RRcJ[BS\\JTSJKTTJ\\SB\\KTUKJSBKPCLBNBLTKTLBNBKBGGCBCDBFDDDBDCBFHCBCH","JRcR[BSdJdSBKTTB\\SRd[deSJSBCPKLJFBDDCDDBFBCBGGCBCDBFDDDBDCBFHCBCH","RZ[RcZ[dR\\[RS\\\\Rd[JdS\\]SR[JSXKTJVJTLCLTJVJSJOOKJKLJFDDDBDCBFHCBCH","JZ[RSJKTBLKBCLLBTKJTS\\]SR[JSXKTJVJTLCLTJVJSJOOKJKLJFDDDBDCBFHCBCH","RZ[RSJ[dR\\[RS\\\\Rd[JdS\\]SR[JSXKTJVJTLCLTJVJSJOOKJKLJFDDDBDCBFHCBCH","RR[ZcR[\\Rd[JSd\\JTSJ\\ST]KBSJKPCLBNBLTKTLBNBKBGGCBCDBFDDDBDCBFHCBCH","RJKJKJKLJLKJKLLJLKJLKLMKJKJKPCLBNBLTKTLBNBKBGGCBCDBFDDDBDCBFHCBCH","JBKJSR[\\Rd[JSd\\JTSJ\\ST]KBSJKPCLBNBLTKTLBNBKBGGCBCDBFDDDBDCBFHCBCH","RJ[BSJKTBLKBCLLBTKJTS\\]SR[JSXKTJVJTLCLTJVJSJOOKJKLJFDDDBDCBFHCBCH","RZ[RcJ[dR\\[RS\\\\Rd[JdS\\]SR[JSXKTJVJTLCLTJVJSJOOKJKLJFDDDBDCBFHCBCH","BZcR[JSdJ\\SBK\\TBLKBTK\\eSJKBCHCDBFBDDCDDBFBCBGGCBCDBFDDDBDCBFHCBCH","BJ[RcJ[dR\\[RS\\\\Rd[JdS\\]SR[JSXKTJVJTLCLTJVJSJOOKJKLJFDDDBDCBFHCBCH","BR[JcR[\\Rd[JSd\\JTSJ\\ST]KBSJKPCLBNBLTKTLBNBKBGGCBCDBFDDDBDCBFHCBCH","ZBCBCBCDBDCBCDDBDCBDCDECBCBCHCDBFBDDCDDBFBCBGGCBCDBFDDDBDCBFHCBCH","ZBcR[BSdJdSBKTTB\\SRd[deSJSBCPKLJFBDDCDDBFBCBGGCBCDBFDDDBDCBFHCBCH","ZJ[RSJKTBLKBCLLBTKJTS\\]SR[JSXKTJVJTLCLTJVJSJOOKJKLJFDDDBDCBFHCBCH","BRSRSRSTRTSRSTTRTSRTSTUSRSRSXKTJVJTLCLTJVJSJOOKJKLJFDDDBDCBFHCBCH","ZRSRSRSTRTSRSTTRTSRTSTUSRSRSXKTJVJTLCLTJVJSJOOKJKLJFDDDBDCBFHCBCH","ZR[JSBK\\BTKJSd\\JTSJ\\ST]KBSJKPCLBNBLTKTLBNBKBGGCBCDBFDDDBDCBFHCBCH","RRSR[BSdJdSBKTTB\\SRd[deSJSBCPKLJFBDDCDDBFBCBGGCBCDBFDDDBDCBFHCBCH","JJcR[JSdJ\\SBK\\TBLKBTK\\eSJKBCHCDBFBDDCDDBFBCBGGCBCDBFDDDBDCBFHCBCH","ZZ[Z[Z[\\Z\\[Z[\\\\Z\\[Z\\[\\][Z[Z[`STJ^BT\\KTTJ^BSJOOKJKLJFDDDBDCBFHCBCH","ZBSBKBSdJdSBKTTB\\SRd[deSJSBCPKLJFBDDCDDBFBCBGGCBCDBFDDDBDCBFHCBCH","JJ[RcJ[dR\\[RS\\\\Rd[JdS\\]SR[JSXKTJVJTLCLTJVJSJOOKJKLJFDDDBDCBFHCBCH","RZcR[JSTJ\\SBK\\TBLKBTK\\eSJKBCHCDBFBDDCDDBFBCBGGCBCDBFDDDBDCBFHCBCH","ZJSB[JSTJ\\SBK\\TBLKBTK\\eSJKBCHCDBFBDDCDDBFBCBGGCBCDBFDDDBDCBFHCBCH","ZRSR[BSdJdSBKTTB\\SRd[deSJSBCPKLJFBDDCDDBFBCBGGCBCDBFDDDBDCBFHCBCH","ZJ[BcJ[dR\\[RS\\\\Rd[JdS\\]SR[JSXKTJVJTLCLTJVJSJOOKJKLJFDDDBDCBFHCBCH","ZbcZ[RS\\JTSJKTTJ\\SB\\KTUKJSBKPCLBNBLTKTLBNBKBGGCBCDBFDDDBDCBFHCBCH","ZZcR[JSTJ\\SBK\\TBLKBTK\\eSJKBCHCDBFBDDCDDBFBCBGGCBCDBFDDDBDCBFHCBCH"].map(s=>Array.from(s,c=>c.charCodeAt(0)-65));

P=Array.from({length:215},(_,i)=>i+3).filter(q=>q%2&&Array.from({length:Math.floor(Math.sqrt(q))-1},(_,j)=>j+2).every(d=>q%d));
const ids=P.flatMap((q,i)=>Array.from({length:9},(_,j)=>[q,j+1,1n<<BigInt(9*i+j)]));
const all=(1n<<BigInt(ids.length))-1n;
const mask=(a)=>{let p=3,s=0n;for(let n=1;n<=9;n++){p+=2*a[n-1];for(const [q,j,b] of ids)if(j===n&&p!==q&&p%q===0)s|=b;}return s;};
const M=[];
function add(s){
 if(s===0n)throw Error("no wheel can separate");
 if(M.some(t=>(s&t)===t))throw Error("constraint redundant");
 for(let i=M.length-1;i>=0;i--)if((s&M[i])===s)M.splice(i,1);
 M.push(s);
}
const ctz=x=>x&-x;
const pop=s=>{let n=0;while(s){s-=ctz(s);n++}return n;};
function solve(k,arr,used=0n,allowed=all,usedCuts=0,cutcap=9){
 if(!arr.length)return used;if(!k)return null;
 const pairs=arr.map(s=>s&allowed).sort((a,b)=>pop(a)-pop(b));
 if(!pairs[0])return null;
 let packing=0,T=0n;for(const s of pairs)if(!(T&s)){T|=s;packing++;}if(packing>k)return null;
 let A=allowed;
 for(let s=pairs[0];s;s-=ctz(s)){
    const b=ctz(s);
    const j=ids.findIndex(t=>t[2]===b)%9, C=usedCuts|(1<<j); const r=pop(BigInt(C))>cutcap?null:solve(k-1,arr.filter(x=>!(x&b)),used|b,A^b,C,cutcap);
    if(r!==null)return r;
    A^=b;
 }return null;
}


for(const h of W){
 let a=[],b=[],violation=false;
 for(let j=0;j<65;j++){
   a=step(a,actual[j]);b=step(b,h[j]);
   if(h[j]<1||h[j]>36||b.some((z,i)=>i!==j&&(z-a[i])%8))throw Error("color or cap");
   violation ||= b.at(-1)>1;
 }
 if(!violation||a.some((z,i)=>z!==b[i])) throw Error("splice");
 const m=mask(h);if(!M.some(t=>(m&t)===t))add(m);
}
if(solve(10,M)!==null||solve(11,M,0n,all,0,4)!==null)throw Error("lower bound");

const four=[[3,4],[3,5],[3,8],[5,4],[5,7],[5,8],[7,5],[7,7],[7,8],[11,5],[11,8],[13,8]];
const five=[[3,3],[3,5],[3,6],[3,7],[3,8],[5,5],[5,8],[7,5],[7,8],[13,7],[13,8]];
function bankCheck(queries){
 const banks=Array.from({length:10},(_,j)=>queries.filter(x=>x[1]===j).map(x=>x[0]));
 let old=[],S=[{d:[],p:3,b:false}];const last=banks.findLastIndex(x=>x.length);
 for(let n=1;n<=65;n++){
   old=step(old,actual[n-1]); const N=new Map();
   for(const {d,p,b} of S)for(let u=old[0]%8||8;u<=36;u+=8){
     const y=p+2*u;
     if(banks[n]?.some(q=>y!==q&&y%q===0))continue;
     const f=step(d,u);
     if(f.some((z,j)=>j&&n!==j+1&&(z-old[j])%8))continue;
     const c=b||f.at(-1)>1,x=n>=last?0:y;
     N.set(String.fromCharCode(...f)+"|"+x+"|"+c,{d:f,p:x,b:c});
   } S=[...N.values()];
 } return S.length>0&&S.every(z=>!z.b);
}
if(!bankCheck(four)||!bankCheck(five))throw Error("displayed banks");
for(let i=1;i<=9;i++)for(let j=i+1;j<=9;j++)for(let k=j+1;k<=9;k++){
 const cuts=[i,j,k];
 if(!W.some(h=>{let p=3;for(let n=1;n<=9;n++){p+=2*h[n-1];if(cuts.includes(n)&&P.some(q=>p!==q&&p%q===0))return false;}return true;}))throw Error("three-cut witness missing");
}

```
