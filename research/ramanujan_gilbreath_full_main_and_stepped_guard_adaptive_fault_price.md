# The full main report plus the stepped guard: adaptive fault prices

For the 55-window main cap report and the original stepped satellite guard, the [fixed raw interval bank](https://github.com/eliottcassidy2000/math/blob/c69a73baaff43032792ef7a2030cd385f3ebf0d4/research/gilbreath_joint_main_and_staggered_satellite_guard_exact_noisy_price.md) costs 7 reads for one visible erasure or 11 for one wrong answer. The exact **adaptive** prices are **5** and **7**, respectively. This is the entire main report, not the solitary width-19 breach whose [two-verdict adaptive price](https://github.com/eliottcassidy2000/math/blob/1e4b5c3ac9c047d06b229a287ba10ccd2631f097/research/gilbreath-248-main-staggered-descent-adaptive-six-noisy-counts.md) is lower.

For the lower bounds pin every nuisance except +46 and +95; the possible reads are then all contiguous intervals on the six variable positions (44,46,48,50,95,98). For the matching strategy restrict the queries to intervals inside [44,50] plus the singleton +98. The intervening fixed heights inside [44,50] add known constants, so these queries are valid in the full model with all other nuisance heights unpinned. The lower bound still allows crossing intervals; the upper bound shows they are unnecessary. The clean pair of horizontal satellite panels is yet another output, priced [here](https://github.com/eliottcassidy2000/math/blob/f7f99fde78e6e2eb2ad31d1c924a5c2335d573b7/research/ramanujan_gilbreath_main_satellite_joint_interval_sum_price.md).

The decision automaton stores masks A,B of states matching the transcript with zero or one disagreement. For a response whose exact mask is M, transition to (A∩M,(B∩M)∪(A∖M)). A wrong numeric answer outside possible sums yields M=0; all such answers have the same effect. A visible erasure leaves both masks unchanged and uses the erasure allowance. Stop only when all surviving states have one report. The safe shortcut is that two different reports remain indistinguishable when their combined remaining lie budgets plus the remaining erasure budget can cover every future query. The replay checks both sides of both exact thresholds.

~~~js
const ALL=(1n<<64n)-1n, report=Array(8).fill(0n);
for(let x=0;x<64;x++){
 const b=i=>x>>i&1;
 const c=[0,1,2,2,1,2,1,2][b(0)+2*(1-b(2))+4*(1-b(3))]+4*b(5);
 report[c]|=1n<<BigInt(x);
}
const Q=[];
for(let a=0;a<6;a++)for(let b=a;b<6;b++){
 const M=Array(b-a+3).fill(0n);
 for(let x=0;x<64;x++){
  let y=0;for(let i=a;i<=b;i++)y+=x>>i&1;
  M[y]|=1n<<BigInt(x);
 }
 Q.push([a,b,M]);
}
function pc(x){let n=0;while(x){x&=x-1n;n++;}return n;}
function solve(separate,lie,depth,erase){
 const bank=Q.filter(([a,b])=>!separate||b<=3||a===5), mem=new Map;
 function ok(A,B,d,s){
  if(report.filter(r=>r&(A|B)).length<=1)return true;
  if(d<=s)return false;
  const c=report.filter(r=>r&A).length;
  if(c>=2&&d<=s+2||c>=1&&d<=s+1)return false;
  const key=[A,B,d,s].join();
  if(mem.has(key))return mem.get(key);
  if(s&&!ok(A,B,d-1,s-1)){mem.set(key,false);return false;}
  for(const [,,M] of bank){
   const C=M.map(m=>[A&m,(B&m)|(A&~m)]);
   C.sort(([x,y],[u,v])=>(3*pc(u)+pc(v))-(3*pc(x)+pc(y)));
   if(C.every(([x,y])=>ok(x,y,d-1,s))){mem.set(key,true);return true;}
  }
  mem.set(key,false);return false;
 }
 return ok(lie?ALL:0n,lie?0n:ALL,depth,erase);
}
if(solve(false,true,6,0)||!solve(true,true,7,0)||
   solve(false,false,4,1)||!solve(true,false,5,1))throw Error('adaptive prices');
~~~

These are finite supplied-height certificates and not a constraint on the consecutive-prime baseline.
