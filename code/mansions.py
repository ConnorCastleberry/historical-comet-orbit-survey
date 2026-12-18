"""Chinese lunar mansions (二十八宿) and common asterisms for comet records.

* MANSIONS: the 28 xiu with their determinative stars (距星) and J2000
  RA/Dec (Hipparcos-based values, rounded to ~1").  The determinative-star
  identifications are the standard ones (e.g. Pan Nai 潘鼐, Sun & Kistemaker
  1997 "The Chinese Sky during the Han"); 箕 = γ Sgr (γ2 Sgr), 奎 = ζ And,
  觜 = λ Ori, 參 = δ Ori, 張 = υ1 Hya.
* ASTERISMS: ~70 asterisms (星官) that occur often in comet records, with a
  representative J2000 centre and a radius (deg) that encloses the main
  stars.  These are approximate (+-2 deg), meant for record matching, not
  for star identification.

Main function: mansion_ra_range(name, jd, du=None, du_tol=1.0) -> RA interval
(mean equator of date) for "N degrees into mansion X" (入X宿N度) using Chinese
degrees (1 du = 360/365.25 deg) measured eastward from the determinative star
in right ascension of date (Chinese 赤道宿度).  The mansion extent at the epoch
is from its determinative star to the next one, so precession changes the
widths naturally (e.g. 觜 is ~2 du wide in Han times but ~0 today).

Also: asterism_region(name, jd) -> (ra_date, dec_date, radius) and
lookup(name) that accepts traditional/simplified/alternative names.
"""
from __future__ import annotations

import os
import numpy as np
import astro

DU = 360.0 / 365.25  # degrees per Chinese du


def _hms(h, m, s):
    return 15.0 * (h + m / 60 + s / 3600)


def _dms(d, m, s):
    sg = -1 if (d < 0 or str(d).startswith("-")) else 1
    return sg * (abs(d) + m / 60 + s / 3600)


# name, pinyin, determinative star, RA J2000 (deg), Dec J2000 (deg), Han width (古度, du)
MANSIONS = [
    ("角", "Jiao", "α Vir (Spica)", _hms(13, 25, 11.6), _dms(-11, 9, 41), 12),
    ("亢", "Kang", "κ Vir", _hms(14, 12, 53.7), _dms(-10, 16, 25), 9),
    ("氐", "Di", "α2 Lib", _hms(14, 50, 52.7), _dms(-16, 2, 30), 15),
    ("房", "Fang", "π Sco", _hms(15, 58, 51.1), _dms(-26, 6, 51), 5),
    ("心", "Xin", "σ Sco", _hms(16, 21, 11.3), _dms(-25, 35, 34), 5),
    ("尾", "Wei (tail)", "μ1 Sco", _hms(16, 51, 52.2), _dms(-38, 2, 51), 18),
    ("箕", "Ji", "γ2 Sgr", _hms(18, 5, 48.5), _dms(-30, 25, 27), 11),
    ("斗", "Dou", "φ Sgr", _hms(18, 45, 39.4), _dms(-26, 59, 27), 26.25),
    ("牛", "Niu", "β Cap", _hms(20, 21, 0.7), _dms(-14, 46, 53), 8),
    ("女", "Nü", "ε Aqr", _hms(20, 47, 40.6), _dms(-9, 29, 45), 12),
    ("虛", "Xu", "β Aqr", _hms(21, 31, 33.5), _dms(-5, 34, 16), 10),
    ("危", "Wei (danger)", "α Aqr", _hms(22, 5, 47.0), _dms(0, 19, 11) * -1, 17),
    ("室", "Shi", "α Peg", _hms(23, 4, 45.7), _dms(15, 12, 19), 16),
    ("壁", "Bi (wall)", "γ Peg", _hms(0, 13, 14.2), _dms(15, 11, 1), 9),
    ("奎", "Kui", "ζ And", _hms(0, 47, 20.3), _dms(24, 16, 2), 16),
    ("婁", "Lou", "β Ari", _hms(1, 54, 38.4), _dms(20, 48, 29), 12),
    ("胃", "Wei (stomach)", "35 Ari", _hms(2, 43, 27.1), _dms(27, 42, 26), 14),
    ("昴", "Mao", "17 Tau (Electra)", _hms(3, 44, 52.5), _dms(24, 6, 48), 11),
    ("畢", "Bi (net)", "ε Tau", _hms(4, 28, 37.0), _dms(19, 10, 50), 16),
    ("觜", "Zi", "λ Ori", _hms(5, 35, 8.3), _dms(9, 56, 3), 2),
    ("參", "Shen", "δ Ori", _hms(5, 32, 0.4), _dms(0, 17, 57) * -1, 9),
    ("井", "Jing", "μ Gem", _hms(6, 22, 57.6), _dms(22, 30, 49), 33),
    ("鬼", "Gui", "θ Cnc", _hms(8, 31, 35.7), _dms(18, 5, 40), 4),
    ("柳", "Liu", "δ Hya", _hms(8, 37, 39.4), _dms(5, 42, 14), 15),
    ("星", "Xing", "α Hya (Alphard)", _hms(9, 27, 35.2), _dms(-8, 39, 31), 7),
    ("張", "Zhang", "υ1 Hya", _hms(9, 51, 28.7), _dms(-14, 50, 48), 18),
    ("翼", "Yi", "α Crt", _hms(10, 59, 46.5), _dms(-18, 17, 56), 18),
    ("軫", "Zhen", "γ Crv", _hms(12, 15, 48.4), _dms(-17, 32, 31), 17),
]
MANSION_NAMES = [m[0] for m in MANSIONS]

# alternative / simplified / long names -> canonical single character
MANSION_ALIASES = {
    "虚": "虛", "娄": "婁", "毕": "畢", "参": "參", "轸": "軫", "张": "張",
    "东井": "井", "東井": "井", "輿鬼": "鬼", "舆鬼": "鬼", "營室": "室", "营室": "室",
    "東壁": "壁", "东壁": "壁", "牽牛": "牛", "牵牛": "牛", "須女": "女", "须女": "女",
    "婺女": "女", "觜觿": "觜", "觜嶲": "觜", "觜觽": "觜", "七星": "星", "南斗": "斗",
    "大火": "心", "天駟": "房", "天驷": "房", "胃宿": "胃",
    # wade-giles / pinyin
    "jiao": "角", "kang": "亢", "di": "氐", "fang": "房", "xin": "心", "wei_tail": "尾", "ji": "箕",
    "dou": "斗", "niu": "牛", "nu": "女", "nü": "女", "xu": "虛", "wei_danger": "危", "shi": "室",
    "bi_wall": "壁", "kui": "奎", "lou": "婁", "wei_stomach": "胃", "mao": "昴", "bi_net": "畢",
    "zi": "觜", "shen": "參", "jing": "井", "gui": "鬼", "liu": "柳", "xing": "星", "zhang": "張",
    "yi": "翼", "zhen": "軫",
}
for _m in MANSION_NAMES:
    MANSION_ALIASES.setdefault(_m + "宿", _m)

# Asterisms: name -> (pinyin, description/main stars, RA J2000 deg, Dec J2000 deg, radius deg)
# Centres/radii are approximate (+-2 deg) and enclose the asterism's main stars.
ASTERISMS = {
    # three enclosures / polar region
    "紫宮": ("Zigong", "Purple Palace enclosure around the pole (Dra/UMi/Cep/Cam); use dec>~+55 of date", 225.0, 78.0, 22.0),
    "紫微": ("Ziwei", "= 紫宮", 225.0, 78.0, 22.0),
    "北極": ("Beiji", "β, γ UMi, 5, 4 UMi, HR 4893 (Han pole stars)", 222.0, 76.0, 6.0),
    "勾陳": ("Gouchen", "α UMi (Polaris) + Cep/UMi stars", 30.0, 86.0, 6.0),
    "天一": ("Tianyi", "10 Dra", 209.0, 64.7, 3.0),
    "太一": ("Taiyi", "8 Dra?", 203.0, 65.0, 3.0),
    "華蓋": ("Huagai", "Cas/Cam stars near pole", 45.0, 70.0, 8.0),
    "傳舍": ("Chuanshe", "Cas/Cam chain", 40.0, 70.0, 10.0),
    "太微": ("Taiwei", "Supreme Subtlety enclosure (Leo/Vir/Com)", 175.0, 10.0, 16.0),
    "五帝座": ("Wudizuo", "β Leo (Denebola) + 4 stars", 177.3, 14.6, 3.0),
    "郎位": ("Langwei", "Coma Berenices cluster", 186.0, 25.0, 5.0),
    "少微": ("Shaowei", "LMi/Leo stars", 157.0, 33.0, 6.0),
    "長垣": ("Changyuan", "Leo stars south of Regulus", 160.0, 5.0, 5.0),
    "靈臺": ("Lingtai", "χ, 59, 58 Leo", 165.0, 5.0, 3.0),
    "明堂": ("Mingtang", "σ, τ, υ Leo", 170.0, 3.0, 3.0),
    "天市": ("Tianshi", "Heavenly Market enclosure (Her/Ser/Oph/Aql)", 258.0, 5.0, 22.0),
    "帝座": ("Dizuo", "α Her (Ras Algethi)", 258.7, 14.4, 2.0),
    # Northern Dipper and neighbours
    "北斗": ("Beidou", "α-η UMa (Big Dipper)", 183.0, 56.0, 13.0),
    "魁": ("Kui (Dipper bowl)", "α, β, γ, δ UMa", 172.0, 58.0, 7.0),
    "杓": ("Shao (Dipper handle)", "ε, ζ, η UMa", 198.0, 53.0, 7.0),
    "天理": ("Tianli", "4 faint stars in the Dipper bowl", 172.0, 58.0, 4.0),
    "文昌": ("Wenchang", "υ, θ, φ, 15, 18 UMa", 143.0, 52.0, 6.0),
    "三台": ("Santai", "ι, κ, λ, μ, ν, ξ UMa", 155.0, 40.0, 10.0),
    "天牢": ("Tianlao", "UMa/CVn faint stars", 165.0, 44.0, 4.0),
    "內階": ("Neijie", "UMa (Lynx border)", 135.0, 60.0, 5.0),
    "天棓": ("Tianbang", "ξ, ν, β, γ Dra, ι Her", 266.0, 54.0, 8.0),
    "天槍": ("Tianqiang", "ι, κ, θ Boo", 216.0, 50.0, 4.0),
    "招搖": ("Zhaoyao", "γ Boo", 218.0, 38.3, 2.0),
    "梗河": ("Genghe", "ε, ρ, σ Boo", 219.0, 29.0, 4.0),
    "大角": ("Dajiao", "α Boo (Arcturus)", 213.9, 19.2, 2.0),
    "攝提": ("Sheti", "Boo stars flanking Arcturus (η, τ, υ / ο, π, ζ Boo)", 216.0, 17.0, 6.0),
    "七公": ("Qigong", "Boo/Her chain", 235.0, 38.0, 9.0),
    "貫索": ("Guansuo", "Corona Borealis", 235.0, 28.0, 5.0),
    "天紀": ("Tianji", "Her/CrB chain", 250.0, 30.0, 8.0),
    "女床": ("Nuchuang", "Her stars", 262.0, 30.0, 4.0),
    "天津": ("Tianjin", "Cygnus (α, γ, δ, ε Cyg ...)", 306.0, 42.0, 9.0),
    "織女": ("Zhinü", "α Lyr (Vega) + ε, ζ Lyr", 279.2, 38.8, 3.0),
    "漸臺": ("Jiantai", "Lyra (δ, β, γ Lyr)", 283.0, 35.0, 3.0),
    "輦道": ("Niandao", "Lyr/Cyg", 290.0, 33.0, 4.0),
    "河鼓": ("Hegu", "α, β, γ Aql (Altair)", 297.7, 8.9, 3.0),
    "左旗": ("Zuoqi", "Sge/Vul stars", 296.0, 19.0, 5.0),
    "右旗": ("Youqi", "Aql stars", 290.0, 2.0, 5.0),
    "天桴": ("Tianfu", "Aql", 301.0, 0.0, 3.0),
    "匏瓜": ("Paogua", "Delphinus", 309.5, 14.0, 3.0),
    "瓠瓜": ("Hugua", "= 匏瓜 (Delphinus)", 309.5, 14.0, 3.0),
    "敗瓜": ("Baigua", "Del/Equ stars", 312.0, 12.0, 3.0),
    "天鉤": ("Tiangou", "Cepheus", 320.0, 65.0, 8.0),
    "造父": ("Zaofu", "δ, ε, ζ, λ Cep", 337.0, 58.0, 4.0),
    "車府": ("Chefu", "Cyg/Lac", 318.0, 43.0, 6.0),
    "騰蛇": ("Tengshe", "Lac/Cyg/And chain", 340.0, 48.0, 12.0),
    "離宮": ("Ligong", "Pegasus (inside 室)", 342.0, 25.0, 7.0),
    "雷電": ("Leidian", "ζ, ξ Peg etc.", 340.0, 12.0, 5.0),
    "羽林": ("Yulin", "Aquarius south", 342.0, -15.0, 12.0),
    "壘壁陣": ("Leibizhen", "Cap/Aqr/Psc chain", 330.0, -15.0, 15.0),
    "北落師門": ("Beiluo Shimen", "α PsA (Fomalhaut)", 344.4, -29.6, 2.0),
    "墳墓": ("Fenmu", "ζ, γ, η, π Aqr", 336.0, -1.0, 3.0),
    "天錢": ("Tianqian", "PsA/Aqr", 335.0, -22.0, 4.0),
    "王良": ("Wangliang", "β, α, κ, η, ζ Cas", 9.0, 58.0, 5.0),
    "策": ("Ce", "γ Cas", 14.2, 60.7, 2.0),
    "閣道": ("Gedao", "ι, ε, δ, θ, ν, ο Cas", 20.0, 62.0, 6.0),
    "附路": ("Fulu", "η Cas", 12.3, 57.8, 2.0),
    "天大將軍": ("Tian dajiangjun", "γ And + Tri + And stars", 32.0, 38.0, 7.0),
    "天將軍": ("Tian jiangjun", "= 天大將軍", 32.0, 38.0, 7.0),
    "天倉": ("Tiancang", "ι, η, θ, ζ, τ, 57 Cet", 22.0, -12.0, 10.0),
    "天囷": ("Tianqun", "α, γ, δ, ν, ξ Cet ...", 40.0, 6.0, 8.0),
    "天廩": ("Tianlin", "Tau (south of Pleiades)", 55.0, 14.0, 3.0),
    "天苑": ("Tianyuan", "Eridanus γ, δ, ε, π, τ ...", 55.0, -11.0, 12.0),
    "大陵": ("Daling", "9, τ, ι, κ, β (Algol), ρ Per", 45.0, 44.0, 6.0),
    "積尸": ("Jishi", "π Per (in 大陵) / also M44 in 鬼", 44.7, 39.7, 1.5),
    "天船": ("Tianchuan", "α, γ, δ, ψ, μ Per", 56.0, 49.0, 6.0),
    "卷舌": ("Juanshe", "ν, ε, ξ, ζ, ο Per", 58.0, 36.0, 5.0),
    "天讒": ("Tianchan", "Per", 58.0, 41.0, 2.0),
    "天街": ("Tianjie", "κ, ω Tau", 66.0, 22.0, 2.0),
    "天高": ("Tiangao", "Tau", 70.0, 25.0, 3.0),
    "天關": ("Tianguan", "ζ Tau", 84.4, 21.1, 2.0),
    "五車": ("Wuche", "α, β, θ, ι Aur, β Tau", 82.0, 38.0, 10.0),
    "天潢": ("Tianhuang", "Aur (inside 五車)", 78.0, 34.0, 3.0),
    "咸池": ("Xianchi", "Aur", 76.0, 32.0, 3.0),
    "參旗": ("Shenqi", "π1-π6 Ori, ο Ori", 73.0, 6.0, 6.0),
    "九斿": ("Jiuyou", "Eri/Ori", 70.0, -2.0, 5.0),
    "玉井": ("Yujing", "β, λ, ψ Eri, τ Ori", 76.0, -6.0, 3.0),
    "伐": ("Fa", "Orion's sword (M42, ι, θ Ori)", 83.8, -5.5, 2.0),
    "參伐": ("Shenfa", "= 伐", 83.8, -5.5, 2.0),
    "司怪": ("Siguai", "η Gem, Ori/Gem stars", 92.0, 20.0, 4.0),
    "鉞": ("Yue", "η Gem", 93.7, 22.5, 1.5),
    "水府": ("Shuifu", "Ori/Mon", 95.0, 10.0, 4.0),
    "北河": ("Beihe", "α, β, ρ Gem (Castor, Pollux)", 114.0, 30.0, 4.0),
    "南河": ("Nanhe", "α, β, ε CMi (Procyon)", 113.0, 7.0, 3.0),
    "五諸侯": ("Wu zhuhou", "θ, τ, ι, υ, φ Gem", 113.0, 28.0, 6.0),
    "積水": ("Jishui", "Gem", 113.0, 34.0, 2.0),
    "積薪": ("Jixin", "Gem/Cnc", 120.0, 27.0, 2.0),
    "水位": ("Shuiwei", "Cnc/CMi", 120.0, 12.0, 5.0),
    "天狼": ("Tianlang", "α CMa (Sirius)", 101.3, -16.7, 2.0),
    "狼": ("Lang", "= 天狼", 101.3, -16.7, 2.0),
    "弧矢": ("Hushi", "CMa/Pup bow", 112.0, -27.0, 8.0),
    "軍市": ("Junshi", "CMa/Lep", 92.0, -22.0, 5.0),
    "野雞": ("Yeji", "ν CMa", 98.0, -19.0, 2.0),
    "老人": ("Laoren", "α Car (Canopus)", 96.0, -52.7, 2.0),
    "南極老人": ("Nanji laoren", "= 老人", 96.0, -52.7, 2.0),
    "天社": ("Tianshe", "Vel/Pup", 135.0, -45.0, 8.0),
    "爟": ("Guan", "Cnc", 125.0, 15.0, 3.0),
    "鬼積尸": ("Gui jishi", "M44 Praesepe", 130.1, 19.7, 1.5),
    "軒轅": ("Xuanyuan", "α Leo (Regulus) up to Lynx: γ, ε, ζ, η Leo ...", 148.0, 25.0, 14.0),
    "御女": ("Yunü", "in 軒轅", 152.0, 12.0, 2.0),
    "酒旗": ("Jiuqi", "ψ, ξ, ω Leo", 146.0, 11.0, 3.0),
    "天相": ("Tianxiang", "Sex", 150.0, -2.0, 3.0),
    "器府": ("Qifu", "Crt/Hya", 165.0, -25.0, 7.0),
    "東咸": ("Dongxian", "Oph (υ, ψ, ...)", 247.0, -17.0, 3.0),
    "西咸": ("Xixian", "Sco/Lib (β Sco region)", 240.0, -18.0, 3.0),
    "鍵閉": ("Jianbi", "ν Sco", 243.0, -19.5, 1.5),
    "鉤鈐": ("Gouqian", "ω1, ω2 Sco", 241.5, -20.7, 1.5),
    "天江": ("Tianjiang", "Oph (θ, 44, ...)", 260.0, -25.0, 3.0),
    "傅說": ("Fuyue", "G Sco", 267.0, -37.0, 2.0),
    "魚": ("Yu", "M7 in Sco tail", 268.5, -34.8, 1.5),
    "建": ("Jian", "ξ, ο, π, ρ Sgr ...", 287.0, -20.0, 4.0),
    "天弁": ("Tianbian", "Sct/Aql", 280.0, -10.0, 4.0),
    "天田": ("Tiantian", "Vir (north of 角)", 200.0, -1.0, 3.0),
    "平道": ("Pingdao", "θ, ι? Vir (by 角)", 198.0, -5.0, 3.0),
    "進賢": ("Jinxian", "Vir", 190.0, -3.0, 2.0),
    "天門": ("Tianmen", "Vir (south of 角)", 203.0, -15.0, 2.0),
    "庫樓": ("Kulou", "Cen", 210.0, -40.0, 10.0),
    "南門": ("Nanmen", "α, ε Cen", 215.0, -58.0, 4.0),
    "騎官": ("Qiguan", "Lup", 225.0, -42.0, 7.0),
    "積卒": ("Jizu", "Sco/Lup", 240.0, -32.0, 3.0),
    "天市垣": ("Tianshiyuan", "= 天市", 258.0, 5.0, 22.0),
    "太微垣": ("Taiweiyuan", "= 太微", 175.0, 10.0, 16.0),
    "紫微垣": ("Ziweiyuan", "= 紫宮", 225.0, 78.0, 22.0),
    "天漢": ("Tianhan", "Milky Way (not a point; give nearby asterism instead)", 0.0, 0.0, 180.0),
    "大火星": ("Dahuo", "α Sco (Antares)", 247.4, -26.4, 2.0),
    "心大星": ("Xin daxing", "α Sco (Antares)", 247.4, -26.4, 2.0),
}

ASTERISM_ALIASES = {
    "紫微宮": "紫宮", "紫宫": "紫宮", "北极": "北極", "勾陈": "勾陳", "钩陈": "勾陳", "鉤陳": "勾陳",
    "华盖": "華蓋", "传舍": "傳舍", "长垣": "長垣", "灵台": "靈臺", "灵臺": "靈臺", "五帝坐": "五帝座",
    "帝坐": "帝座", "郎位": "郎位", "三能": "三台", "天棒": "天棓", "天枪": "天槍", "招摇": "招搖",
    "摄提": "攝提", "贯索": "貫索", "天纪": "天紀", "织女": "織女", "渐台": "漸臺", "辇道": "輦道",
    "败瓜": "敗瓜", "天钩": "天鉤", "车府": "車府", "腾蛇": "騰蛇", "螣蛇": "騰蛇", "离宫": "離宮",
    "雷电": "雷電", "垒壁阵": "壘壁陣", "北落": "北落師門", "北落师门": "北落師門", "坟墓": "墳墓",
    "阁道": "閣道", "天大将军": "天大將軍", "大将军": "天大將軍", "天将军": "天大將軍", "天仓": "天倉",
    "天廪": "天廩", "天船": "天船", "卷舌": "卷舌", "天谗": "天讒", "天关": "天關", "五车": "五車",
    "参旗": "參旗", "九游": "九斿", "参伐": "參伐", "钺": "鉞", "五诸侯": "五諸侯", "积水": "積水",
    "积薪": "積薪", "军市": "軍市", "野鸡": "野雞", "轩辕": "軒轅", "器府": "器府", "东咸": "東咸",
    "键闭": "鍵閉", "钩钤": "鉤鈐", "傅说": "傅說", "进贤": "進賢", "天门": "天門", "库楼": "庫樓",
    "南门": "南門", "骑官": "騎官", "积卒": "積卒", "天汉": "天漢", "河漢": "天漢", "銀河": "天漢",
    "积尸": "積尸", "北斗魁": "魁", "斗魁": "魁", "斗杓": "杓", "斗柄": "杓", "文昌宮": "文昌",
    "天市垣": "天市", "太微宮": "太微", "太微庭": "太微", "大微": "太微", "天庭": "太微",
    "参": "參", "大辰": "心",
}


def _canon(name: str) -> tuple[str, str] | None:
    """Return ('mansion', canonical) or ('asterism', canonical) or None."""
    n = name.strip()
    key = n.lower()
    if n in MANSION_NAMES:
        return ("mansion", n)
    if n in ASTERISMS:
        return ("asterism", n)
    if n in ASTERISM_ALIASES and ASTERISM_ALIASES[n] in ASTERISMS:
        return ("asterism", ASTERISM_ALIASES[n])
    if n in ASTERISM_ALIASES and ASTERISM_ALIASES[n] in MANSION_NAMES:
        return ("mansion", ASTERISM_ALIASES[n])
    if n in MANSION_ALIASES:
        return ("mansion", MANSION_ALIASES[n])
    if key in MANSION_ALIASES:
        return ("mansion", MANSION_ALIASES[key])
    return None


def lookup(name):
    """Return dict(kind, name, pinyin, ra, dec, radius|None, desc) in J2000."""
    c = _canon(name)
    if c is None:
        raise KeyError(f"unknown mansion/asterism: {name}")
    kind, n = c
    if kind == "mansion":
        k = MANSION_NAMES.index(n)
        m = MANSIONS[k]
        return dict(kind=kind, name=n, pinyin=m[1], desc=m[2], ra=m[3], dec=m[4], radius=None, index=k)
    a = ASTERISMS[n]
    return dict(kind=kind, name=n, pinyin=a[0], desc=a[1], ra=a[2], dec=a[3], radius=a[4])


def determinative_ra_date(jd):
    """RA (deg, mean equator of date) of the 28 determinative stars at jd.
    Proper motions are neglected (largest effect among these stars < 0.3 deg
    in 3000 yr)."""
    ra = np.array([m[3] for m in MANSIONS]); dec = np.array([m[4] for m in MANSIONS])
    return astro.j2000_to_date(ra, dec, jd)


def _width(ra, k):
    """Width (deg) of mansion k given determinative RAs of date.  If the next
    determinative lies (slightly) WEST of this one - which happens to 觜/參
    after ~1300 AD because of precession - the width is 0, not ~360."""
    w = (ra[(k + 1) % 28] - ra[k]) % 360.0
    return 0.0 if w > 180 else w


def mansion_widths_du(jd):
    """Equatorial widths (du) of the 28 mansions at epoch jd."""
    ra, _ = determinative_ra_date(jd)
    return np.array([_width(ra, k) for k in range(28)]) / DU


def mansion_ra_range(name, jd, du=None, du_tol=1.0):
    """RA interval (deg, mean equator of date) for a mansion statement.

    name : mansion (any alias), e.g. '井', '東井', 'jing'
    du   : 'N du into the mansion' (入宿度), Chinese degrees; None = anywhere
           in the mansion.
    du_tol: half-width (du) to allow around the stated du.
    Returns (ra_lo, ra_hi) with ra_hi possibly > 360 if wrapping.
    """
    c = _canon(name)
    if c is None or c[0] != "mansion":
        raise KeyError(f"not a mansion: {name}")
    k = MANSION_NAMES.index(c[1])
    ra, dec = determinative_ra_date(jd)
    start = ra[k]
    width = _width(ra, k)
    if du is None:
        return (start, start + max(width, 0.01))
    centre = start + du * DU
    return (centre - du_tol * DU, centre + du_tol * DU)


def mansion_of(ra_date, jd):
    """Which mansion (and du into it) contains a given RA of date."""
    ra, _ = determinative_ra_date(jd)
    best = None
    for k in range(28):
        d = (ra_date - ra[k]) % 360.0
        if d < _width(ra, k):
            best = (MANSION_NAMES[k], d / DU)
    if best is None:  # in the gap created by a negative-width mansion: nearest start to the west
        k = int(np.argmin((ra_date - ra) % 360.0))
        best = (MANSION_NAMES[k], ((ra_date - ra[k]) % 360.0) / DU)
    return best


def asterism_region(name, jd=None):
    """(ra, dec, radius) for an asterism; precessed to equator of date if jd."""
    d = lookup(name)
    if d["kind"] == "mansion":
        # use the mansion's determinative star with a radius covering the xiu stars
        rad = 8.0
    else:
        rad = d["radius"]
    ra, dec = d["ra"], d["dec"]
    if jd is not None:
        r, de = astro.j2000_to_date(np.array([ra]), np.array([dec]), jd)
        ra, dec = float(r[0]), float(de[0])
    return ra, dec, rad


if __name__ == "__main__":
    import sys
    jd = astro.jd_from_calendar(-100, 1, 1)
    w = mansion_widths_du(jd)
    print("Mansion widths at -100 (du) vs classical Han values:")
    for (m, *_r, han), x in zip(MANSIONS, w):
        print(f"  {m} {x:6.2f}  Han {han}")
    print("sum", w.sum())
