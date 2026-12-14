// Four times the trial cost, so every gadget check is integral.
const abs=Math.abs;
function gate(s,x,y,z){
 const a=2*(1+s)+1,b=5,c=-2*(3+s);
 return a*abs(x-z)+b*abs(y-z)+c*abs(z)+4*abs(x+y)+4*abs(s*x+y)+(4-a)*abs(x)+(4-b)*abs(y);
}
let tested=0;
for(let s=2;s<=17;s++)for(let x=-25;x<=25;x++)for(let y=-25;y<=25;y++){
 const f=Math.min(...[0,x,y].map(z=>gate(s,x,y,z)));
 const zero=(y===-x||y===-s*x);
 if(f<0||(f===0)!==zero)throw Error(JSON.stringify({s,x,y,f}));
 if(x*y<0 && f!==4*Math.min(abs(x+y),abs(s*x+y)))throw Error('opposite-sign identity');
 tested++;
}
for(let s=2;s<=17;s++) for(let z=-25;z<=25;z++)
 if(gate(s,0,0,z)!==2*abs(z))throw Error('hidden zero-boundary direction');
console.log({tested});
