"""match-fixdates: write matches/date_fixes.csv from manual review of derive/review output (decisions hard-coded below).
Inputs: /tmp/fd/derive.tsv (match-fixdates_derive.py), /tmp/fd/sample60.tsv (random recheck, seed 20261215)."""
import csv
H = 'record_id,file,date_julian_recorded,date_precision_recorded,date_original,proposed_date_julian,proposed_precision,proposed_end_date_julian,action,basis,notes'.split(',')
D = [
# malformed / unparseable date_julian
('india-tibet-012','records2/india-tibet.csv','1264-07/08','month','662 AH, Sun in Leo','1264-07','month','1264-08','PARSE_FIX','662 AH began 1263-11-04; Sun in (tropical) Leo ~1264-07-14..08-14 Julian','range written with slash; comet = C/1264 N1 (July-Oct 1264)'),
('india-tibet-013','records2/india-tibet.csv','1402-02/03','month','803 AH','1402-02','month','1402-03','PARSE_FIX','803 AH = 1400-08-22..1401-08-11 does not contain the comet; 804 AH (1401-08-11..1402-07-31) does','date follows the identified comet C/1402 D1 (Feb-Mar 1402); text year 803 AH is off by one'),
('india-tibet-021','records2/india-tibet.csv','1459/1470','year',"within Srivara's account (c. 1459-1470)",'1459','year','1470','PARSE_FIX','account spans 1459-1470','very uncertain; keep end_date 1470 to express the range'),
('mesoamerica-010','records2/mesoamerica.csv','','','time of Huemac, before the fall of Tollan (legendary)','','undated','','PARSE_FIX','legendary; no calendar date','leave undated; exclude from matching'),
# lunar-calendar recomputation (sxtwl + ganzhi rule (JDN+49)%60)
('cn-early-012','records/cn-early.csv','-481','year','魯哀公十三年冬十一月','-0481-10','month','','REFINE','sxtwl lunar m11 = -0481-09-26..-0481-10-24','Chunqiu (Lu) calendar month numbering may differ from sxtwl reconstruction by 1-2 months; low confidence'),
('cn-early-024','records/cn-early.csv','-233-02','month','秦王政十三年正月','-0233-01','month','','FIX','sxtwl m1 = -0234-12-22..-0233-01-19 (Qin calendar)','recorded Julian month is one month late'),
('cn-early-031','records/cn-early.csv','-153-02','month','漢景帝三年正月(乙巳)','-0153-02-27','day','','REFINE','乙巳 = m1 day 22 (ganzhi rule ok)',''),
('cn-medieval-094','records/cn-medieval.csv','0459-01','month','太安四年十一月','0458-12','month','','FIX','太安4 = 458; m11 = 0458-11-22..0458-12-20','recorded 0459-01 falls in m12/m1'),
('cn-song-075','records/cn-song.csv','1131-09','month','紹興元年九月','1131-10','month','','FIX_MINOR','m9 = 1131-09-23..10-22','Julian-month label of the lunar month'),
('cn-song-076','records/cn-song.csv','1131-09','month','紹興元年九月','1131-10','month','','FIX_MINOR','m9 = 1131-09-23..10-22','Julian-month label of the lunar month'),
('cn-song-107','records/cn-song.csv','1210-02','month','大安二年二月','1210-03','month','','FIX_MINOR','m2 = 1210-02-26..03-26',''),
('korea-japan-074','records/korea-japan.csv','1041-08','month','靖宗 7年 8月','1041-09','month','','FIX_MINOR','m8 = 1041-08-30..09-27',''),
('korea-japan-075','records/korea-japan.csv','1041-10','month','靖宗 7年 10月','1041-11','month','','FIX_MINOR','m10 = 1041-10-28..11-26',''),
('korea-japan-105','records/korea-japan.csv','1145-06','month','久安元年 5月3日〜6月18日','1145-05-26','day','1145-07-08','REFINE','5/3 = 1145-05-26, 6/18 = 1145-07-08 (Chinese calendar; Japanese may differ by 1 d)','C/1145 = 1P/Halley'),
('korea-japan-116','records/korea-japan.csv','1220-12','month','高宗 7年 12月','1221-01','month','','FIX_MINOR','m12 = 1220-12-27..1221-01-24',''),
('korea-japan-349','records/korea-japan.csv','1579-09','month','己卯年 9月','1579-10','month','','FIX_MINOR','m9 = 1579-09-21..10-19 (Gregorian)',''),
('korea-japan-192','records/korea-japan.csv','1402-01-17','day','応永9年 正月','1402-01-17','day','','KEEP_FLAG','応永9 正月 = 1402-02-02..03-03 (Chinese calendar)','Western date from archive summary contradicts 正月; original text unavailable. If 正月 is right the sighting is Feb 1402'),
('cn-early-086','records/cn-early.csv','85-05','month','元和二年夏四月乙巳','85-05','month','','KEEP_FLAG','m4 = 0085-05-13..06-10 contains no 乙巳 (0085-05-08 = m3/26)','scribal or calendar difference; derive proposal 0086 rejected'),
('cn-medieval-009','records/cn-medieval.csv','0246-11-17','day','正始七年十一月癸亥','0246-11-17','day','','KEEP_FLAG','m11 = 0246-11-26..12-24 has no 癸亥; recorded = m10/22','alt 0247-01-16 (m12/23)'),
('cn-medieval-025','records/cn-medieval.csv','0276-08-22','day','咸寧二年六月甲戌','0276-08-22','day','','KEEP_FLAG','m6 = 0276-06-29..07-27 has no 甲戌; recorded = m7/26','alt 0276-06-23 (m5/25)'),
('cn-medieval-054','records/cn-medieval.csv','0349-11-08','day','永和五年十一月乙卯','0349-11-08','day','','KEEP_FLAG','m11 = 0349-11-27..12-25 has no 乙卯; recorded = m10/12','alt 0350-01-07 (m12/13)'),
('cn-medieval-104','records/cn-medieval.csv','0501-03-02','day','永元三年二月壬戌','0501-03-02','day','','KEEP_FLAG','m2 = 0501-03-05..04-03; 壬戌 0501-03-02 is 3 d before (m1/27)','derive proposal 0502 rejected (wrong era year); new-moon difference of Southern Qi calendar plausible'),
('cn-medieval-120','records/cn-medieval.csv','0568-08-27','day','光大二年六月壬子','0568-08-27','day','','KEEP_FLAG','m6 = 0568-07-10..08-08 has no 壬子; recorded = m7/19','alt 0568-06-28 (m5/18); derive proposal 0567 rejected'),
('cn-ming-105','records/cn-ming.csv','1619-01-26','day','万历四十六年十一月丙寅','1619-01-26','day','','KEEP_FLAG','m11 = 1618-12-17..1619-01-15 has no 丙寅; recorded = m12/11','alt 1618-11-27 (m10/11)'),
('cn-ming-112','records/cn-ming.csv','1640-12-21','day','崇祯十三年十月丙戌','1640-12-21','day','','KEEP_FLAG','m10 = 1640-11-13..12-12 has no 丙戌; recorded = m11/9','alt 1640-10-22 (m9/8); derive proposal 1639 rejected'),
('cn-ming-117','records/cn-ming.csv','1673-03-10','day','康熙十二年二月癸巳','1673-03-10','day','','KEEP_FLAG','m2 = 1673-03-18..04-16 has no 癸巳; recorded = m1/22','alt 1673-05-09 (m3/23); derive proposal 1672 rejected'),
('cn-ming-126','records/cn-ming.csv','1690-08-24','day','康熙二十九年八月己酉','1690-08-24','day','','KEEP_FLAG','m8 = 1690-09-03..10-01 has no 己酉; recorded = m7/20','alt 1690-10-23 (m9/22); derive proposal 1691 rejected'),
('cn-song-009','records/cn-song.csv','0989-08-13','day','端拱二年六月戊子','0989-08-13','day','','KEEP_FLAG','m6 = 0989-07-06..08-03 has no 戊子; recorded = m7/10','1P/Halley 989 (T 989-09-05) favours Aug 13 over alt 0989-06-14'),
('cn-song-117','records/cn-song.csv','1231-01','month','正大七年十二月庚寅','1231-01','month','','KEEP_FLAG','m12 = 1231-01-05..02-03 has no 庚寅',''),
('vietnam-057','records2/vietnam.csv','1668-03','month','黎玄宗景治六年春正月己丑','1668-03','month','','KEEP_FLAG','m1 = 1668-02-12..03-12 has no 己丑','derive proposal 1667 rejected; comet of March 1668 (C/1668 E1) fits recorded month'),
('vietnam-058','records2/vietnam.csv','1676-08','month','黎永治元年秋七月壬戌','1676-08','month','','KEEP_FLAG','m7 = 1676-08-09..09-07 has no 壬戌',''),
('vietnam-059','records2/vietnam.csv','1680-12-25','day','黎熙宗正和元年冬十月庚申','1680-12-25','day','','KEEP_FLAG','m10 = 1680-11-21..12-20 has no 庚申; recorded = m11/5','C/1680 V1 bright tail late Dec favours recorded date over alt 1680-10-26'),
('vietnam-060','records2/vietnam.csv','1681-03','month','黎熙宗正和二年春二月甲寅','1681-03','month','','KEEP_FLAG','m2 = 1681-03-20..04-17; 甲寅 = 1681-04-18 (m3/1, one day after)','possible day 1681-04-18 if Le calendar month was 1 d late'),
('vietnam-067','records2/vietnam.csv','1701-05','month','黎熙宗正和二十二年夏四月甲寅','1701-05','month','','KEEP_FLAG','m4 = 1701-05-08..06-05 has no 甲寅 (05-04 = m3/27)','derive proposal 1702 rejected'),
('cn-ming-064','records/cn-ming.csv','1485-01-17','day','成化二十年岁暮 至 二十一年正旦','1485-01-17','day','','KEEP_FLAG','1485-01-17 = 正旦 (m1/1); sighting began at 岁暮 (end of lunar year 1484)','start date could be a few days earlier'),
# derive flags that are artefacts (record correct)
('cn-early-029','records/cn-early.csv','-154-01','month','漢景帝二年冬十二月','-154-01','month','','KEEP','m12 = -0154-01-18..02-16; overlap with recorded month','label convention only'),
('cn-early-074','records/cn-early.csv','55-12-06','day','建武三十一年(十月)—中元元年二月二十二日','55-12-06','day','','KEEP','recorded start = m10/28 consistent with 十月','derive parsed the end of the range'),
('cn-early-102','records/cn-early.csv','133-02-09','day','陽嘉元年閏十月(sic)十七日己丑','133-02-09','day','','KEEP','己丑 = 閏12/17 (sic resolved by recorder)',''),
('cn-medieval-092','records/cn-medieval.csv','0451-05-17','day','元嘉二十八年五月 (Nan shi: 四月乙卯)','0451-05-17','day','','KEEP','Nan shi 四月乙卯 = m4/1 ok',''),
('cn-ming-075','records/cn-ming.csv','1529-01-25','day','嘉靖八年正月立春日','1529-01-25','day','','KEEP','立春 1529 = Jan 25 Julian','solar-term date governs'),
('deep-goryeo-009','records/deep-goryeo.csv','1032-10','month','德宗 元年 9月 癸亥朔','1032-10','month','','KEEP_FLAG','癸亥朔 fits m9 of 1033 (1033-09-26), not 1032','solar halo, not a comet; recorder already notes it'),
('deep-goryeo-027','records/deep-goryeo.csv','1107-01-07','day','睿宗 元年 11月 己巳 (read 12月)','1107-01-07','day','','KEEP','己巳 = m12/12 as recorder reads',''),
('korea-japan-046','records/korea-japan.csv','0681-11-02','day','天武天皇10年 9月壬子 (16日)','0681-11-02','day','','KEEP','壬子 ok; Chinese calendar day 17 vs Japanese 16 (1-d calendar difference)',''),
('korea-japan-149','records/korea-japan.csv','1304-02-07','day','忠烈王 30年 1月1日 甲寅','1304-02-07','day','','KEEP','甲寅 ok; 1-d calendar difference',''),
('korea-japan-170','records/korea-japan.csv','1366-10-26','day','恭愍王 15年 9月23日 辛丑','1366-10-26','day','','KEEP','辛丑 ok; 1-d calendar difference',''),
('korea-japan-171','records/korea-japan.csv','1366-10-27','day','恭愍王 15年 9月24日 壬寅','1366-10-27','day','','KEEP','壬寅 ok; 1-d calendar difference',''),
('korea-japan-191','records/korea-japan.csv','1392-03-22','day','恭讓王 4年 2月20日 庚辰','1392-03-22','day','','KEEP','庚辰 ok; sxtwl day 29 vs text 20 (text day number likely 二十九 abbreviated)',''),
('korea-japan-264','records/korea-japan.csv','1531-08-04','day','中宗 26年 8月4日 乙酉','1531-08-04','day','','KEEP','record date = observation date 閏6/22 (sxtwl ok); 8/4 乙酉 = 1531-09-14 is the report date',''),
('korea-japan-374','records/korea-japan.csv','1601-12-20','day','宣祖 34年 12月15日 戊寅','1601-12-20','day','','KEEP','record date = observation 11/26 (Gregorian, sxtwl ok); report 12/15 戊寅 = 1602-01-07',''),
('vietnam-003','records2/vietnam.csv','-155-12','month','漢景帝二年冬十一月','-155-12','month','','KEEP','m11 = -0155-12-19..-0154-01-17',''),
('vietnam-052','records2/vietnam.csv','1618-11-27','day','弘定十九年十一月 (注 十月十一日)','1618-11-27','day','','KEEP','注 10/11 = 1618-11-27 ok',''),
('cn-early-073','records/cn-early.csv','54-06-09','day','建武三十年閏(四)月甲午','54-06-09','day','','KEEP','甲午 ok (sxtwl has no leap m4 in 54; Han calendar did)',''),
('korea-japan-003','records/korea-japan.csv','-0003-03-24','day','lunar 2月 기유(27)','-0003-03-24','day','','KEEP_FLAG','己酉 not in m2; recorder used day 27','already noted in record'),
]
rows = [dict(zip(H, d)) for d in D]
seen = {r['record_id'] for r in rows}
for l in open('/tmp/fd/sample60.tsv', encoding='utf-8'):
    f, i, st, dj, pr, do = l.rstrip('\n').split('\t')
    if i in seen: continue
    basis = {'OK': 'sxtwl + ganzhi rule agree', 'NONCJK': 'manual conversion check (Olympiad/AUC/AM/Kalends/Hijri/Aztec year/OS->NS)', 'NO_LUNAR_MONTH': 'sxtwl lunar month check'}[st]
    rows.append(dict(record_id=i, file=('records2/' if f in ('mesoamerica.csv','insular.csv','rus-slavic.csv','persian-ottoman-other.csv','vietnam.csv','india-tibet.csv','byzantine.csv','syriac.csv','armenian-georgian.csv') else 'records/') + f,
        date_julian_recorded=dj, date_precision_recorded=pr, date_original=do, proposed_date_julian=dj, proposed_precision=pr,
        proposed_end_date_julian='', action='RECHECK_OK', basis=basis, notes='random 60-record recheck (seed 20261215)'))
with open('/mnt/project-files/comets/matches/date_fixes.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, H); w.writeheader(); w.writerows(rows)
print(len(rows))
