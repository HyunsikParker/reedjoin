"use strict";
(() => {
const $ = id => document.getElementById(id);
const {doc,info,items} = JSON.parse($("data").textContent);
const ax=[0,1,2].map(i=>"XYZ"[(info.axis+i)%3]);
const count=items.length, state=Array(count).fill("");
const fmt=n=>String(n).padStart(2,"0"), num=i=>fmt(info.first+i);
const pinned=info.mode==="pinned";
const sampleBack=items.some(item=>item.original);
$("originalLabel").hidden=!sampleBack;
$("helpReference").hidden=!sampleBack;
const set=(id,value)=>{$(id).textContent=value;};
const on=(id,fn)=>{$(id).addEventListener("click",fn);};
const nodes=[];
let here=0, mode="slices", pixels, levels;
let yaw=-0.38, pitch=0.68, drag=null;
const plural=(n,s)=>n===1?s:s+"s";
const green="#74ffcd", amber="#ffbd62";
set("badge",info.example?"Synthetic CT":pinned?"Two specified ends":"Open ends");
set("heading",pinned?"Check the path":"Inspect the joins");
set("summary",(info.example?"Synthetic volume. ":"")+(pinned?
  sampleBack?"Switch on Recorded to compare the new fit with the source line.":"Compare the CT fit with the curve through the two end tangents.":
  "Follow the dot through the CT. Keep a join only if the fiber continues."));
set("foot",info.example?"Synthetic example · Generated with OpenAI Codex":
  "Local copy · Includes CT samples and trace coordinates. Keep this file with the source data.");
if(info.example){
  const a=document.createElement("a");
  a.href="https://github.com/HyunsikParker/reedjoin";
  a.textContent="Code, data sources and tests ↗";
  a.target="_blank";a.rel="noopener noreferrer";$("source").append(a);
}else set("source","Reedjoin · Offline review");
set("navFoot",pinned?"The two ends are fixed. Only the line between them changes.":
  info.low+" low ends · "+info.high+" high ends. "+info.offered+" of "+info.available+
  " assigned pairs in this queue.");
set("helpMode",pinned?
  "The solid line averages two fits, one from a straight line and one from a curve. Spread measures how far the two fits differ, in CT voxels. A large spread calls for a closer look.":
  "Labels show tree:node IDs on the low and high sides. Texture measures how well nearby patches agree. Swap cost measures how much worse the best remaining assignment gets if you remove this join. Neither number is a probability.");
set("helpCredit","OpenAI Codex wrote and tested this tool, including the example and guide.");
set("howmany",count+" "+plural(count,"item"));
on("guide",()=>$("help").showModal());
if(!count){
  $("empty").hidden=false;$("workspace").hidden=true;$("progressBox").hidden=true;
  set("emptyText",info.offered?"The offset is past the last item. Use a smaller offset.":
  info.available?"No pair passed the shortlist. Check the CT origin before reviewing lower-ranked proposals.":
  "Check the cut axis, open ends and crop origin. Each path needs five voxels of image on either side.");
  return;
}
const current=()=>items[here];
const statusText=v=>({keep:"Kept",pass:"Passed","":"Unreviewed"}[v]);
function makeQueue(){
 items.forEach((r,i)=>{
   const b=document.createElement("button");
   const index=document.createElement("span"),meta=document.createElement("span");
   const name=document.createElement("strong"),status=document.createElement("span"),icon=document.createElement("span");
   index.className="idx";index.textContent=num(i);
   meta.className="rowInfo";status.className="rowFlag";icon.className="mark";
   name.textContent=r.low+" → "+r.high;
   b.title=name.textContent;
   meta.append(name,status);icon.setAttribute("aria-hidden","true");b.append(index,meta,icon);
   b.onclick=()=>move(i);$("items").append(b);nodes.push({b,status,icon});
 });
}
function refresh(){
 const kept=state.filter(v=>v==="keep").length;
 const seen=state.filter(Boolean).length;
 set("count",seen+" / "+count+" reviewed");set("kept",kept+" kept");
 $("progress").max=count;$("progress").value=seen;
 $("export").disabled=kept===0;
 set("exportLabel","Export ("+kept+")");
 $("previous").disabled=here===0;$("next").disabled=here===count-1;
 $("clear").hidden=!state[here];set("decision",statusText(state[here]));
 nodes.forEach(({b,status,icon},i)=>{
   b.dataset.v=state[i];b.setAttribute("aria-current",String(i===here));
   status.textContent=state[i]?statusText(state[i]):items[i].focused===false?"Lower priority":"Unreviewed";
   icon.textContent=state[i]==="keep"?"✓":state[i]==="pass"?"–":"";
 });
}
function label(title,value){
 const holder=document.createElement("div"),name=document.createElement("small"),val=document.createElement("span");
 holder.className="stat";val.className="mini";
 name.textContent=title;val.textContent=value;holder.append(name,val);$("stats").append(holder);
}
function tone(array){
 const bins=new Uint32Array(256);
 let n=0;
 for(const z of array){if(z){bins[z]++;n++;}}
 const quantile=p=>{let k=0;for(let j=1;j<256;j++){k+=bins[j];if(k>=p*n)return j;}return 255;};
 const a=quantile(.012),b=quantile(.997);
 return Uint8ClampedArray.from({length:256},(_,i)=>!i?0:b<=a?i:14+226*(i-a)/(b-a));
}
function move(i){
 if(i<0||i>=count)return;
 here=i;
 const r=current();
 set("no",num(i));set("chosen",r.low+" → "+r.high);
 $("range").value=12;
 pixels=Uint8Array.from(atob(r.pixels),c=>c.charCodeAt(0));
 levels=tone(pixels);
 $("stats").replaceChildren();
 label("Gap along "+ax[0],(r.path[24][0]-r.path[0][0]).toFixed(1)+" vx");
 label("Texture",r.texture.toFixed(3));
 label(pinned?"Fit spread":"Swap cost",pinned?r.spread.toFixed(2)+" vx":r.margin.toFixed(2));
 const notice=$("notice");
 notice.hidden=true;
 if(pinned&&(r.texture<.45||r.spread>2)){
   notice.hidden=false;
   notice.textContent=r.texture<.45?
     "Little image support. Check the CT and crop position before keeping this line.":
     "The two fits disagree by more than two voxels. Inspect the center before keeping it.";
 }
 refresh();
 const b=nodes[i].b,area=$("items");
 const br=b.getBoundingClientRect(),ar=area.getBoundingClientRect();
 if(br.bottom>ar.bottom)area.scrollTop+=br.bottom-ar.bottom;
 if(br.top<ar.top)area.scrollTop+=br.top-ar.top;
 if(br.right>ar.right)area.scrollLeft+=br.right-ar.right;
 if(br.left<ar.left)area.scrollLeft+=br.left-ar.left;
 draw();
}
function choose(v){
 const prev=here;state[here]=v;
 const offset=Array.from({length:count},(_,i)=>(here+i+1)%count).find(i=>!state[i]);
 if(v&&offset!==undefined)move(offset);else refresh();
 const done=state.every(Boolean);
 set("status","Join "+num(prev)+": "+statusText(v)+". "+(done?"Review complete.":"Now on "+num(here)+"."));
 if(done)set("decision","Reviewed all");
}
function stage(canvas){
 const W=canvas.clientWidth,H=canvas.clientHeight,scale=Math.min(2,window.devicePixelRatio||1);
 canvas.width=Math.max(1,Math.round(W*scale));canvas.height=Math.max(1,Math.round(H*scale));
 const c=canvas.getContext("2d");c.scale(scale,scale);c.lineCap="round";c.lineJoin="round";
 return {c,W,H};
}
function stroke(c,line,color,width=2,dash=[]){
 if(!line.length)return;
 c.beginPath();c.setLineDash(dash);c.strokeStyle=color;c.lineWidth=width;
 c.moveTo(...line[0]);for(const p of line.slice(1))c.lineTo(...p);
 c.stroke();c.setLineDash([]);
}
function dot(c,p,r=4,color=green){
 c.beginPath();c.arc(...p,r,0,2*Math.PI);c.fillStyle=color;c.fill();
 c.strokeStyle="#0b1818";c.lineWidth=1.5;c.stroke();
}
function plane(id,h,v,k,focus,rank){
 const {c,W,H}=stage($(id));
 const {shape:s,origin:o,path,base,before,after}=current();
 const S=s[h],T=s[v],unit=[1,s[0],s[0]*s[1]];
 const fixed=Math.max(0,Math.min(s[k]-1,Math.round(focus[k]-o[k])));
 const off=fixed*unit[k];
 const scratch=document.createElement("canvas");scratch.width=S;scratch.height=T;
 const ctx=scratch.getContext("2d"),m=ctx.createImageData(S,T);
 for(let y=0;y<T;y++)for(let x=0;x<S;x++){
   const j=4*(y*S+x),p=pixels[off+x*unit[h]+y*unit[v]],val=levels[p];
   m.data[j]=p?val:14;m.data[j+1]=p?val:22;m.data[j+2]=p?val:22;m.data[j+3]=255;
 }
 ctx.putImageData(m,0,0);
 const mid=(path[0][v]+path[24][v])/2;
 const reach=Math.max(...path.concat(base).map(q=>Math.abs(q[v]-mid)));
 const scale=Math.min(W/S,H/(k===0?T:Math.min(T,2*reach+19)));
 const X=(W-S*scale)/2,Y=(H-T*scale)/2;
 c.imageSmoothingEnabled=true;c.imageSmoothingQuality="high";c.drawImage(scratch,X,Y,S*scale,T*scale);
 const pt=q=>[X+scale*(q[h]-o[h]+.5),Y+scale*(q[v]-o[v]+.5)];
 if($("overlay").checked){
   const p=pt(focus);
   c.save();
   c.beginPath();c.rect(X,Y,S*scale,T*scale);c.clip();
   if(k!==0){
     stroke(c,[[p[0],0],[p[0],H]],"#f6fff69e",1,[3,4]);
     for(const bank of [before,after])stroke(c,bank.map(pt),"#ebf7edcf",1.5);
     if($("base").checked)stroke(c,base.map(pt),amber,2,[5,5]);
     stroke(c,path.map(pt),"#103d3399",4.1);
     stroke(c,path.map(pt),green,1.9);
     if($("original").checked && current().original)
        stroke(c,current().original.map(pt),"#d6a3ff",2.3,[2,3]);
     for(const a of [path[0],path[24]])dot(c,pt(a),3.3,"#f6fff8");
     dot(c,p);
   }else{
     const [a,b]=p,gap=9;
     if($("original").checked && current().original){
       const near=current().original.reduce((x,y)=>Math.abs(x[0]-focus[0])<Math.abs(y[0]-focus[0])?x:y);
       dot(c,pt(near),4,"#d6a3ff");
     }
     for(const ln of [[[a-gap,b],[0,b]],[[a+gap,b],[W,b]],[[a,b-gap],[a,0]],[[a,b+gap],[a,H]]])
       stroke(c,ln,"#bffae1c7",1,[4,4]);
     if($("base").checked){const [u,w]=pt(base[rank]);c.strokeStyle=amber;c.lineWidth=1.7;c.strokeRect(u-4,w-4,8,8);}
     c.beginPath();c.arc(a,b,7,0,Math.PI*2);c.strokeStyle=green;c.lineWidth=2;c.stroke();
     dot(c,p,2.5);
   }
   c.restore();
 }
 const length=scale*5;
 if(W>175){
   c.font="11px monospace";c.fillStyle="#10201de3";c.fillRect(W-36-length,H-28,28+length,19);
   c.fillStyle="#fcfff9";c.fillRect(W-17-length,H-18,length,1.5);c.fillText("5",W-30-length,H-14);
 }
}
function orbit(point){
 const {c,W,H}=stage($("orbitView"));
 const {path,before,after,base}=current();
 const visible=l=>l.filter(q=>Math.abs(q[0]-l[0][0])<=14);
 const a=visible(before),b=visible(after);
 const center=path[0].map((v,i)=>(v+path[24][i])*.5);
 const radius=Math.max(15,...path.concat(base).map(p=>Math.abs(p[1]-center[1])+6),
   ...path.concat(base).map(p=>Math.abs(p[2]-center[2])+6));
 const ends=[path[0][0],path[24][0]];
 const frames=ends.map(x=>[[-1,-1],[1,-1],[1,1],[-1,1],[-1,-1]].map(([y,z])=>
   [x,center[1]+y*radius,center[2]+z*radius]));
 function turn(p){
   const [u,v,w]=p.map((n,i)=>n-center[i]);
   const U=Math.cos(yaw)*u+Math.sin(yaw)*v,V=Math.cos(yaw)*v-Math.sin(yaw)*u;
   return [U,w*Math.cos(pitch)+V*Math.sin(pitch)];
 }
 const extent=a.concat(b,frames.flat(),base,path).map(turn);
 const s=Math.min((W*.45)/Math.max(...extent.map(p=>Math.abs(p[0]))),
   H*.42/Math.max(...extent.map(p=>Math.abs(p[1]))));
 const project=p=>{const [x,y]=turn(p);return [W/2+x*s,H/2+y*s];};
 for(let i=0;i<4;i++)stroke(c,frames.map(f=>project(f[i])),"#425852",1,[3,6]);
 for(const f of frames){
  const u=f.map(project);
  stroke(c,u,"#55716a",1);c.fillStyle="#92f4cc09";c.fill();
  for(const t of [1,2,3])for(const dim of [1,2]){
    const xy=f[0].slice(),end=f[2].slice();
    end[dim]=xy[dim]=center[dim]+(t-2)*radius/2;
    stroke(c,[project(xy),project(end)],"#445c56",.7);
  }
 }
 stroke(c,a.map(project),"#ecf4ef",2.7);stroke(c,b.map(project),"#ecf4ef",2.7);
 if($("overlay").checked){
  if($("base").checked)stroke(c,base.map(project),amber,2.5,[6,6]);
  stroke(c,path.map(project),green,2.9);
  if($("original").checked && current().original)
     stroke(c,current().original.map(project),"#d6a3ff",2.7,[2,3]);
  for(const r of [path[0],path[24]])dot(c,project(r),4,"#f5faf8");
  dot(c,project(point),5);
 }
}
function draw(){
 if(!current()||!pixels)return;
 const i=Number($("range").value),point=current().path[i];
 set("pos",fmt(i+1)+"/25");
 set("coordinates",[0,1,2].map(k=>ax[k]+" "+Math.round(point[k])).join("  "));
 if(mode==="orbit"){orbit(point);return;}
 plane("cut1",0,1,2,point,i);plane("cut2",0,2,1,point,i);plane("cut3",1,2,0,point,i);
}
function show(v){
 mode=v;
 $("space").hidden=mode!=="orbit";$("planes").hidden=mode!=="slices";
 for(const id of ["slices","orbit"])$(id).setAttribute("aria-pressed",String(v===id));
 draw();
}
set("cap1",ax[0]+" · "+ax[1]);set("cap2",ax[0]+" · "+ax[2]);set("cap3",ax[1]+" · "+ax[2]);
on("orbit",()=>show("orbit"));on("slices",()=>show("slices"));
on("resetView",()=>{yaw=-.38;pitch=.68;draw();});
const viewer=$("orbitView");
viewer.addEventListener("pointerdown",e=>{
 viewer.setPointerCapture(e.pointerId);drag=[e.clientX,e.clientY,yaw,pitch];
});
viewer.addEventListener("pointermove",e=>{
 if(!drag)return;
 yaw=drag[2]+(e.clientX-drag[0])*.009;
 pitch=drag[3]-(e.clientY-drag[1])*.009;draw();
});
viewer.addEventListener("lostpointercapture",()=>{drag=null;});
viewer.addEventListener("keydown",e=>{
 const delta={ArrowLeft:[-.12,0],ArrowRight:[.12,0],ArrowUp:[0,.12],ArrowDown:[0,-.12]}[e.key];
 if(delta){e.preventDefault();e.stopPropagation();yaw+=delta[0];pitch+=delta[1];draw();}
});
for(const id of ["range","overlay","base","original"])$(id).oninput=draw;
on("previous",()=>move(here-1));on("next",()=>move(here+1));
on("keep",()=>choose("keep"));on("pass",()=>choose("pass"));on("clear",()=>choose(""));
document.addEventListener("keydown",e=>{
 if(e.defaultPrevented||e.altKey||e.ctrlKey||e.metaKey||e.repeat||document.querySelector("dialog[open]"))return;
 if(e.key==="ArrowLeft"&&e.target!==$("range")){e.preventDefault();move(here-1);}
 if(e.key==="ArrowRight"&&e.target!==$("range")){e.preventDefault();move(here+1);}
 if(e.key.toLowerCase()==="k")choose("keep");
 if(e.key.toLowerCase()==="s")choose("pass");
});
function selected(){
 return items.map((r,i)=>({row:r,id:num(i)})).filter((obj,i)=>state[i]==="keep");
}
function nml(list){
 const xml=document.implementation.createDocument(null,"things");
 const root=xml.documentElement;
 function add(parent,name,attrs={}){
   const el=xml.createElement(name);
   for(const [k,v] of Object.entries(attrs))el.setAttribute(k,String(v));
   parent.appendChild(el);return el;
 }
 const lens=$("extend").checked?"joined":"middle";
 const params=add(root,"parameters");
 add(params,"experiment",{name:doc.name});
 add(params,"scale",{x:doc.scale,y:doc.scale,z:doc.scale,unit:doc.unit});
 add(params,"offset",{x:0,y:0,z:0});add(params,"time",{ms:0});
 const first=list[0].row[lens];
 const [x,y,z]=first[Math.floor(first.length/2)];
 add(params,"editPosition",{x,y,z});add(params,"editRotation",{xRot:0,yRot:0,zRot:0});
 add(params,"zoomLevel",{zoom:1});add(params,"activeNode",{id:1});
 let index=0;
 list.forEach(({row,id},j)=>{
   const tree=add(root,"thing",{id:j+1,name:"Reedjoin "+id,isVisible:true,
     "color.r":.10,"color.g":.78,"color.b":.64,"color.a":1});
   const points=add(tree,"nodes"),edges=add(tree,"edges");
   row[lens].forEach(([x,y,z],k)=>{
     index++;
     add(points,"node",{id:index,x,y,z,radius:1.5,rotX:0,rotY:0,rotZ:0,inVp:0,inMag:1,bitDepth:8,interpolation:false,time:0});
     if(k)add(edges,"edge",{source:index-1,target:index});
   });
 });
 for(const field of ["branchpoints","comments","groups"])add(root,field);
 return '<?xml version="1.0" encoding="UTF-8"?>\n'+new XMLSerializer().serializeToString(xml);
}
function save(name,s,mime){
 const uri=URL.createObjectURL(new Blob([s],{type:mime}));
 const a=document.createElement("a");a.href=uri;a.download=name;
 document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(uri),2000);
 set("downloadStatus","Requested "+name+". Check your downloads.");
}
on("export",()=>{
 const n=selected().length;if(!n)return;
 set("saveTitle","Export "+n+" "+plural(n,"path"));set("downloadStatus","");
 $("save").showModal();
});
on("download",()=>save($("extend").checked?"reedjoin.nml":"reedjoin-middle.nml",nml(selected()),"application/xml"));
on("records",()=>{
 const data={units:"full-resolution XYZ voxels",axis:ax[0],mode:info.mode,synthetic:info.example,
    pairs:selected().map(({row:r,id})=>({id,low:r.low,high:r.high,xyz:r.xyz,texture:r.texture,
    margin:r.margin,priority:r.priority,spread:r.spread}))};
 save("reedjoin.json",JSON.stringify(data,null,2),"application/json");
});
window.addEventListener("resize",draw);
makeQueue();move(0);
})();