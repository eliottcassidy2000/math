function price(A,B){
const N=A*B,all=(1<<N)-1,pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const row=Array.from({length:A},(_,i)=>((1<<B)-1)<<(B*i));
const col=Array.from({length:B},(_,j)=>row.reduce((s,_,i)=>s|(1<<(B*i+j)),0));
const axes=[...row,...col];
function done(S){if(S&1)return true;if(pop(S&row[0])>=2||pop(S&col[0])>=2)return true;return pop(S)>=3&&!axes.some(a=>(S&~a)===0);}
const out=[];for(let e=0;e<=N-B-1;e++){
const want=e===0?1:e<=B-2?e+2:e+3;const m=new Map();
function win(U,S,b,d){if(done(S))return true;if(!d||U===all||!done(S|(all^U)))return false;const k=U+","+S+","+b+","+d;if(m.has(k))return m.get(k);let winVal=false;for(let V=all^U;V;V&=V-1){const x=V&-V;if(win(U|x,S|x,b,d-1)&&(b===0||win(U|x,S,b-1,d-1))){winVal=true;break;}}m.set(k,winVal);return winVal;}
if(win(0,0,e,want-1)||!win(0,0,e,want))throw Error([A,B,e,want]);out.push(want);
}
return out;}
for(const [A,B] of [[2,2],[2,3],[2,4],[2,5],[3,3],[3,4]])console.log([A,B,price(A,B)]);
