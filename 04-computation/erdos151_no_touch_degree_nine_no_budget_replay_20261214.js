const rows=[];
for(let u=30;u<=31;u++)for(let e=5;e<=36;e++)
 for(let w=0;w<=9;w++)for(let D=w;D<=11;D++)
  for(let t=0;t<=2+w-D;t++){
   const C=Math.min(e-Math.ceil(w/2),(9-w)*(8-w)/2);
   for(let b=Math.max(w+t,3*u-72+2*e+D-w+t-C);b<=u;b++)
    for(let A=w;A<=Math.min(D,9,b-t);A++){
      const F=b-A-t;
      const lo=2*b-A-t,hi=Math.min(2*b-A+6*t,6*Math.min(D,9),
        72-2*e-D-2*(u-b),D<9?56-D-(u-b):Infinity);
      let loss=(9-w)*(8-w)/2;
      // w=7, b=29, one clean outsider uses both nonsimple parents.
      if(u===30&&e===5&&D===9&&w===7&&b===29&&t===0)loss=0;
      const j=Math.max(0,F-6*(9-A)-loss,b-w-t-6*Math.min(9-w,D-w));
      for(let h=lo;h<=hi;h++)rows.push({u,e,D,w,b,t,h,A,j});
    }
  }

const shape=new Map();
const data=(k)=>shape.set(k,(shape.get(k)??0)+1);
for(const {u,e,D,w,b,t,h,A,j} of rows){
 const F=b-A-t;
 if(A===9){
   if(w!==7&&w!==8&&w!==9)throw Error('simple count');
   if(w>=8){if(F<19)throw Error('not dense');data(F>20?'Mantel':'nine core');}
   else{
    if(u!==30||e!==5||D!==9||t!==0||j!==20||b<29||b>30)throw Error('seven of nine');
    data('nine core with seven simple');
   }
 }else if(A===8){
   if(w===8&&b===29){
    if(u!==30||e!==5||D!==9||t!==0||h!==50||F!==21)throw Error('W three contacts');
    data('W three contacts contradiction');
   }else{
    if(w!==7&&w!==8)throw Error('eight core simple count');
    if(b!==30&&!(w===7&&b===29&&u===30&&e===5&&D===9&&t===0&&h===50))throw Error('eight chart');
    if(F-(b===29?5:6)<15)throw Error('eight core too sparse');
    data('eight core');
   }
 }else if(A===7){
   if(w!==7||u!==30||e!==5||D!==9||t!==0||b<29||b>30||
      h!==(b===29?51:53)||F!==b-7)throw Error('seven core');
   data(b===29?'W independent union contradiction':'seven core');
 }else throw Error('unexpected');
}
if(rows.length!==43||Math.max(...rows.map(x=>x.h+x.j))!==75)throw Error('ledger totals');
// If a 2-by-3 all-simple support chart existed, each of six cells
// could authorize row blockers, column blockers, or neither, never both.
// Since each column needs one row-type cell and each row needs two
// column-type cells, there is no assignment. Independent 3^6 replay:
for(let i=0;i<3**6;i++){
 const z=Array.from({length:6},(_,j)=>Math.floor(i/3**j)%3);
 const cols=[0,1,2].every(j=>z[j]===1||z[3+j]===1);
 const row=[0,1].every(j=>z.slice(3*j,3*j+3).filter(x=>x===2).length>=2);
 if(cols&&row)throw Error('2-by-3 orientation');
}
console.log(Object.fromEntries(shape));
