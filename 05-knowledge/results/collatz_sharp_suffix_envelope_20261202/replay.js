const S=12, budget=Array.from({length:S+1},(_,j)=>{let x=3n**BigInt(j);return x.toString(2).length-1;});
const Q=[0n];for(let j=1;j<=S;j++)Q.push(3n*Q[j-1]+(1n<<BigInt(budget[j-1])));
const zero={};
function assert(b){if(!b)throw Error("replay failed");}
let checked=0, leaves=0;
for(let s=1;s<=S;s++){
 const k=budget[s]+1, extrema=new Map();
 function add(w,B){const old=extrema.get(w);if(!old)extrema.set(w,[B,B]);else{if(B<old[0])old[0]=B;if(B>old[1])old[1]=B;}}
 function step(h,p,B,w){
   if(h===k){if(p===s){leaves++;let prefix="";for(let i=0;i<=w.length;i++){add(prefix,B);prefix+=w[i]??"";}}return;}
   if(h>budget[p])return;
   if(p<s)step(h+1,p+1,3n*B+(1n<<BigInt(h)),w+"1");
   step(h+1,p,B,w+"0");
 }
 step(0,0,0n,"");
 for(const [w,[low,high]] of extrema){
   if(w.length===k)continue;
   let B=0n,p=0;for(let h=0;h<w.length;h++)if(w[h]==="1"){B=3n*B+(1n<<BigInt(h));p++;}
   const r=s-p,P=3n**BigInt(r);
   const lo=P*B+(1n<<BigInt(w.length))*(P-(1n<<BigInt(r)));
   const hi=Q[s]-P*(Q[p]-B);
   assert(lo===low&&hi===high);checked++;
 }
}
console.log({S,leaves,checked,Q12:String(Q[12])});
