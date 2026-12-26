from PIL import Image, ImageDraw, ImageFont
import random
W,H=1200,630
img=Image.new('RGB',(W,H),(7,17,43)); d=ImageDraw.Draw(img)
for y in range(H):
    d.line([(0,y),(W,y)],fill=(7+int(10*y/H),17+int(20*y/H),43+int(40*y/H)))
random.seed(7656)
for _ in range(220):
    x,y=random.randrange(W),random.randrange(H); r=random.choice([1,1,2,2,3])
    d.ellipse([x-r,y-r,x+r,y+r],fill=(255,255,240))
d.ellipse([880,70,1080,270],fill=(245,230,170)); d.ellipse([930,55,1110,235],fill=(10,25,60))
def font(s,b=False):
    p='/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf' if b else '/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'
    return ImageFont.truetype(p,s)
d.text((70,150),'Night Sky Tonight',font=font(76,True),fill='white')
d.text((72,260),'Moon Phase  -  Planets  -  Telescope Calculator',font=font(34),fill=(190,215,255))
d.text((72,340),'Free tools in simple English, by Starry Nights',font=font(30),fill=(220,230,255))
d.ellipse([70,470,190,590],outline=(140,190,255),width=6); d.line([(160,560),(260,660)],fill=(140,190,255),width=10)
img.save('og.png',optimize=True)
print('og.png',img.size)
