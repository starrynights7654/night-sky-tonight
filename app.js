"use strict";
/* Night Sky Tonight — original implementation.
   Planets: heliocentric Keplerian elements/rates published by NASA JPL
   (Standish, Approximate Positions of the Planets, Table 1, 1800-2050),
   converted to Earth-centred (geocentric) vectors before measuring the
   angle from the Sun (elongation). That Earth view is why Venus can never
   exceed about 47 degrees from the Sun.
   Moon: low-precision lunar/solar longitude series with the main periodic
   perturbation terms; phase from Moon-Sun ecliptic longitude difference.
   2027 Full Moon table uses U.S. Naval Observatory instants (UTC). */
const D2R=Math.PI/180;
function norm360(x){x%=360;return x<0?x+360:x}
function sinD(x){return Math.sin(x*D2R)}
function cosD(x){return Math.cos(x*D2R)}
function keplerE(M,e){M=norm360(M);let E=M+e*(180/Math.PI)*sinD(M)*(1+e*cosD(M));
 for(let i=0;i<12;i++){E=E-(E-e*(180/Math.PI)*sinD(E)-M)/(1-e*cosD(E))}return E}
const ELEMENTS={
 Mercury:[0.38709927,0.20563593,7.00497902,252.25032350,77.45779628,48.33076593,0.00000037,0.00001906,-0.00594749,149472.67411175,0.16047689,-0.12534081],
 Venus:[0.72333566,0.00677672,3.39467605,181.97909950,131.60246718,76.67984255,0.00000390,-0.00004107,-0.00078890,58517.81538729,0.00268329,-0.27769418],
 Earth:[1.00000261,0.01671123,-0.00001531,100.46457166,102.93768193,0,0.00000562,-0.00004392,-0.01294668,35999.37244981,0.32327364,0],
 Mars:[1.52371034,0.09339410,1.84969142,-4.55343205,-23.94362959,49.55953891,0.00001847,0.00007882,-0.00813131,19140.30268499,0.44441088,-0.29257343],
 Jupiter:[5.20288700,0.04838624,1.30439695,34.39644051,14.72847983,100.47390909,-0.00011607,-0.00013253,-0.00183714,3034.74612775,0.21252668,0.20469106],
 Saturn:[9.53667594,0.05386179,2.48599187,49.95424423,92.59887831,113.66242448,-0.00125060,-0.00050991,0.00193609,1222.49362201,-0.41897216,-0.28867794]};
function heliocentric(name,date){
 const el=ELEMENTS[name];
 const T=(date.getTime()/86400000+2440587.5-2451545.0)/36525;
 const a=el[0]+el[6]*T,e=el[1]+el[7]*T,I=el[2]+el[8]*T,L=el[3]+el[9]*T,peri=el[4]+el[10]*T,node=el[5]+el[11]*T;
 const w=peri-node,M=L-peri,E=keplerE(M,e);
 const xp=a*(cosD(E)-e),yp=a*Math.sqrt(1-e*e)*sinD(E);
 const r=Math.hypot(xp,yp),nu=Math.atan2(yp,xp)/D2R,u=nu+w;
 return [r*(cosD(node)*cosD(u)-sinD(node)*sinD(u)*cosD(I)),
         r*(sinD(node)*cosD(u)+cosD(node)*sinD(u)*cosD(I)),
         r*(sinD(u)*sinD(I))];
}
function planetElongations(date){
 const earth=heliocentric("Earth",date),sun=earth.map(c=>-c);
 const sunLon=norm360(Math.atan2(sun[1],sun[0])/D2R);
 const out={};
 for(const name of ["Mercury","Venus","Mars","Jupiter","Saturn"]){
  const p=heliocentric(name,date),g=p.map((c,i)=>c-earth[i]);
  const dot=g.reduce((s,c,i)=>s+c*sun[i],0);
  const len=Math.hypot(...g)*Math.hypot(...sun);
  const elong=Math.acos(Math.max(-1,Math.min(1,dot/len)))/D2R;
  const diff=norm360(Math.atan2(g[1],g[0])/D2R-sunLon);
  out[name]={elongation:elong,side:diff<180?"evening (east of Sun)":"morning (west of Sun)",east:diff<180};
 }
 return out;
}
function moonSunLongitude(date){
 const d=date.getTime()/86400000-10956.0;
 const wS=282.9404+4.70935e-5*d,eS=0.016709-1.151e-9*d,MS=norm360(356.0470+0.9856002585*d);
 const ES=MS+eS*(180/Math.PI)*sinD(MS)*(1+eS*cosD(MS));
 const vS=Math.atan2(Math.sqrt(1-eS*eS)*sinD(ES),cosD(ES)-eS)/D2R;
 const sunLon=norm360(vS+wS);
 const N=125.1228-0.0529538083*d,inc=5.1454,wm=318.0634+0.1643573223*d,a=60.2666,em=0.054900;
 const Mm=norm360(115.3654+13.0649929509*d),E=keplerE(Mm,em);
 const xv=a*(cosD(E)-em),yv=a*Math.sqrt(1-em*em)*sinD(E);
 const v=Math.atan2(yv,xv)/D2R,r=Math.hypot(xv,yv),u=v+wm;
 const x=r*(cosD(N)*cosD(u)-sinD(N)*sinD(u)*cosD(inc));
 const y=r*(sinD(N)*cosD(u)+cosD(N)*sinD(u)*cosD(inc));
 let lon=norm360(Math.atan2(y,x)/D2R);
 const Lm=norm360(N+wm+Mm),Dm=norm360(Lm-sunLon),F=norm360(Lm-N);
 lon+=-1.274*sinD(Mm-2*Dm)+0.658*sinD(2*Dm)-0.186*sinD(MS)-0.059*sinD(2*Mm-2*Dm)
      -0.057*sinD(Mm-2*Dm+MS)+0.053*sinD(Mm+2*Dm)+0.046*sinD(2*Dm-MS)
      +0.041*sinD(Mm-MS)-0.035*sinD(Dm)-0.031*sinD(Mm+MS)-0.015*sinD(2*F-2*Dm)
      +0.011*sinD(Mm-4*Dm);
 return {moon: norm360(lon), sun: sunLon};
}
function phaseAngle(date){const s=moonSunLongitude(date);return norm360(s.moon-s.sun)}
function nextPhase(date,target){
 let t=new Date(date.getTime()),prev=phaseAngle(t);
 for(let i=0;i<240;i++){
  const nt=new Date(t.getTime()+6*3600000),nd=phaseAngle(nt);
  const da=norm360(target-prev),db=norm360(nd-prev);
  if(db>0&&db>=da&&da<30){
   let lo=t,hi=nt;
   for(let j=0;j<40;j++){const mid=new Date((lo.getTime()+hi.getTime())/2);
    if(norm360(phaseAngle(mid)-prev)<da)lo=mid;else hi=mid}
   return hi;
  }
  t=nt;prev=nd;
 }
 return null;
}
const FULL_MOONS_2027=[["Wolf","2027-01-22T12:17:00Z"],["Snow","2027-02-20T23:23:00Z"],
 ["Worm","2027-03-22T10:44:00Z"],["Pink","2027-04-20T22:27:00Z"],
 ["Flower","2027-05-20T10:59:00Z"],["Strawberry","2027-06-19T00:44:00Z"],
 ["Buck","2027-07-18T15:45:00Z"],["Sturgeon","2027-08-17T07:29:00Z"],
 ["Harvest","2027-09-15T23:03:00Z"],["Hunter's","2027-10-15T13:47:00Z"],
 ["Beaver","2027-11-14T03:26:00Z"],["Cold","2027-12-13T16:09:00Z"]];
function nextFullMoon(date){
 for(const[,iso]of FULL_MOONS_2027){const d=new Date(iso);if(d>date)return d}
 return nextPhase(date,180);
}
function moonInfo(date){
 const angle=phaseAngle(date);
 const illum=(1-cosD(angle))/2*100;
 const age=angle/360*29.530588853;
 const names=["New Moon","Waxing Crescent","First Quarter","Waxing Gibbous","Full Moon","Waning Gibbous","Last Quarter","Waning Crescent"];
 const name=names[Math.floor((angle/360)*8+0.5)%8];
 const nextFull=nextFullMoon(date);
 const toFull=(nextFull-date)/86400000;
 return {age,illum,name,angle,toFull,nextFull};
}
function fmt(d){return d.toLocaleString(undefined,{weekday:"short",year:"numeric",month:"short",day:"numeric",hour:"numeric",minute:"2-digit"})}
function setText(id,t){const e=document.getElementById(id);if(e)e.textContent=t}
function planetLines(date){
 const p=planetElongations(date);const lines=[];
 for(const name of Object.keys(p)){
  const e=p[name].elongation;
  const verdict=e<15?"too close to Sun":e<30?"hard, low in twilight":e>120?"well placed, much of night":"visible for part of night";
  lines.push(`${name}: about ${e.toFixed(0)} degrees from Sun, ${p[name].side} — ${verdict}.`);
 }
 return lines;
}
function tonight(){
 const now=new Date(),m=moonInfo(now);
 setText("moonResult",`Today: ${m.name}\nMoon age: ${m.age.toFixed(1)} days\nSunlit part: about ${m.illum.toFixed(0)}%\nNext Full Moon: about ${fmt(m.nextFull)} in your local time (${m.toFull.toFixed(1)} days away).\n\nPlanets tonight (angle from the Sun, seen from Earth):\n${planetLines(now).join("\n")}`);
 setText("todayMoonFact",`Today, ${fmt(now)}, the Moon is a ${m.name}, about ${m.illum.toFixed(0)}% sunlit. The next Full Moon is about ${fmt(m.nextFull)} in your local time.`);
 setText("todayPlanetsFact",`Today, ${fmt(now)}, planet angles from the Sun seen from Earth are: ${planetLines(now).join(" ")}`);
}
function telescopeCalc(){
 const ap=+document.getElementById("aperture").value,fl=+document.getElementById("focal").value,ep=+document.getElementById("eyepiece").value;
 if(!(ap>0&&fl>0&&ep>0)){setText("scopeResult","Enter positive numbers.");return}
 const mag=fl/ep,ratio=fl/ap,exit=ap/mag,maxUseful=ap*2,minUseful=ap/7;
 const see=ap<60?"Moon craters, Jupiter's four large moons, Saturn as a small oval.":ap<90?"Moon craters and mountains, Jupiter cloud belts, Saturn's rings clearly in steady air.":ap<140?"More Moon detail, Saturn's rings and Titan, bright nebulae and star clusters from dark sky.":ap<200?"Faint galaxies and nebulae begin to show from dark sky, plus fine planetary detail.":"Deep-sky objects, globular clusters and faint galaxies from a dark site.";
 const verdict=mag>maxUseful?"Magnification is above the usual useful limit. Image will be dim and shaky.":exit<0.5?"Exit pupil is very small. Image may look dim.":exit>7?"Exit pupil is larger than a dark-adapted eye. Some light is wasted.":"This eyepiece is in a sensible range for this telescope.";
 setText("scopeResult",`Magnification: ${mag.toFixed(0)}x\nFocal ratio: f/${ratio.toFixed(1)}\nExit pupil: ${exit.toFixed(1)} mm\nUseful magnification range: about ${minUseful.toFixed(0)}x to ${maxUseful.toFixed(0)}x\n\nWhat you can see with ${ap} mm: ${see}\n\n${verdict}`);
}
function moonCalendar(){
 const body=document.getElementById("moonRows");if(!body)return;
 body.innerHTML=FULL_MOONS_2027.map(([name,iso])=>{
  const d=new Date(iso);
  const utc=d.toUTCString().slice(0,22)+" UTC";
  return `<tr><td>${name} Moon</td><td>${utc}</td><td>${fmt(d)}</td></tr>`;
 }).join("");
}
function planetCalc(){
 const input=document.getElementById("planetDate").value;
 const date=input?new Date(input):new Date();
 const lines=[`Guide for ${fmt(date)}, seen from Earth.`,"Elongation means angle from the Sun. Under about 15 degrees is too close to the Sun. East = evening sky, West = morning sky.","",...planetLines(date),"","Method: NASA JPL Keplerian elements converted to Earth-centred positions, so Venus stays within about 47 degrees of the Sun. This is not exact altitude. Weather, horizon, latitude and twilight decide what you see. Never look at the Sun through a telescope."];
 setText("planetResult",lines.join("\n"));
}
if(typeof document!=="undefined")document.addEventListener("DOMContentLoaded",()=>{
 tonight();moonCalendar();
 const p=document.getElementById("planetDate");
 if(p&&!p.value){p.value=new Date().toISOString().slice(0,16);planetCalc()}
});
if(typeof module!=="undefined")module.exports={moonInfo,planetElongations,nextFullMoon,FULL_MOONS_2027,phaseAngle};
