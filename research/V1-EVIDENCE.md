# شواهد نسخهٔ اول | مرور مرحلهٔ ششم

[وضعیت جاری](README.md) · [پروندهٔ ۰۰۰](stages/000-scope.md) · [گزارش مرحلهٔ ششم](../results/step6_boltz2/summary.md)

این فهرست نشان می‌دهد در دو اجرای قبلی چه چیزی ثبت و استفاده شد. انتخاب ویژگی برای V2 باز است.

## روش بررسی

در [کامیت مبنا](https://github.com/omidiz/molecule/tree/1695d0473fea43c73a35a630cf8ac81695bbcea0) فهرست `options.columns` در فایل اجرای هر هدف را با نام لایه و نام ویژگی در `layers[].features[]` از فرمول ذخیره‌شدهٔ همان هدف تطبیق دادیم. ملاک حضور، عضویت در فرمول نهایی است. تعداد ستون‌های یک روش مقایسه‌ای ممکن است متفاوت باشد.

| هدف | فهرست ستون‌ها | فرمول نهایی | گزارش ارزیابی |
|---|---|---|---|
| DRD2 | [run.json](https://github.com/omidiz/molecule/blob/1695d0473fea43c73a35a630cf8ac81695bbcea0/results/step6_boltz2/neuro-drd2/run.json) | [formula.json](https://github.com/omidiz/molecule/blob/1695d0473fea43c73a35a630cf8ac81695bbcea0/results/step6_boltz2/neuro-drd2/formula.json) | [benchmark.json](https://github.com/omidiz/molecule/blob/1695d0473fea43c73a35a630cf8ac81695bbcea0/results/step6_boltz2/neuro-drd2/benchmark.json) |
| 5-HT2A | [run.json](https://github.com/omidiz/molecule/blob/1695d0473fea43c73a35a630cf8ac81695bbcea0/results/step6_boltz2/neuro-5ht2a/run.json) | [formula.json](https://github.com/omidiz/molecule/blob/1695d0473fea43c73a35a630cf8ac81695bbcea0/results/step6_boltz2/neuro-5ht2a/formula.json) | [benchmark.json](https://github.com/omidiz/molecule/blob/1695d0473fea43c73a35a630cf8ac81695bbcea0/results/step6_boltz2/neuro-5ht2a/benchmark.json) |

در هر دو اجرا از ۲۴ ستون شیمی، ۱۷ مورد و از ۱۳ ستون فیزیک، ۱۰ مورد وارد فرمول نهایی شدند. هر شش خروجی زیستی حضور داشتند. این تطابق به معنی یکسان بودن پارامترها یا کامل بودن همهٔ ردیف‌ها نیست.

- **در فرمول** یعنی این ویژگی جزو ۳۳ عضو فرمول ذخیره‌شده برای هر دو هدف بوده است. این عبارت میزان اهمیت آن را نشان نمی‌دهد.
- **ثابت** یعنی در `meta.fit.dropped_features` علت حذف، ثابت بودن مقدار در ردیف‌های آموزش ثبت شده است. این حکم دربارهٔ داده‌های دیگر نیست.
- **بدون تابع پیش‌فرض** یعنی نام ستون با هیچ الگوی [تعریف‌شده در آن نسخه](https://github.com/omidiz/molecule/blob/1695d0473fea43c73a35a630cf8ac81695bbcea0/src/molcompat/formula/spec.py) تطابق نداشته است. در این مورد از روی غیبت ستون نمی‌توان دربارهٔ ارزش اطلاعاتی آن داوری کرد.

## فهرست ستون‌ها

### شیمی

| ردیف | نام کامل در اجرا | توضیح | وضعیت در هر دو فرمول |
|---|---|---|---|
| ۱ | `chemistry.mw` | جرم مولکولی | در فرمول |
| ۲ | `chemistry.clogp` | چربی‌دوستی محاسباتی | در فرمول |
| ۳ | `chemistry.tpsa` | مساحت سطح قطبی توپولوژیک | در فرمول |
| ۴ | `chemistry.hbd` | تعداد دهنده‌های پیوند هیدروژنی | در فرمول |
| ۵ | `chemistry.hba` | تعداد پذیرنده‌های پیوند هیدروژنی | در فرمول |
| ۶ | `chemistry.rotatable_bonds` | تعداد پیوندهای چرخش‌پذیر | در فرمول |
| ۷ | `chemistry.heavy_atoms` | تعداد اتم‌های غیرهیدروژنی | بدون تابع پیش‌فرض |
| ۸ | `chemistry.formal_charge` | بار رسمی کل | ثابت |
| ۹ | `chemistry.rings` | تعداد حلقه‌ها | در فرمول |
| ۱۰ | `chemistry.aromatic_rings` | تعداد حلقه‌های آروماتیک | در فرمول |
| ۱۱ | `chemistry.fsp3` | سهم کربن‌های با هیبریداسیون sp³ | در فرمول |
| ۱۲ | `chemistry.stereocenters` | تعداد مراکز فضایی | در فرمول |
| ۱۳ | `chemistry.lipinski_violations` | تعداد نقض‌های قاعدهٔ لیپینسکی | در فرمول |
| ۱۴ | `chemistry.qed` | شاخص ترکیبی شباهت دارویی | در فرمول |
| ۱۵ | `chemistry.cns_mpo_clogp` | مؤلفهٔ چربی‌دوستی در امتیاز عصبی | بدون تابع پیش‌فرض |
| ۱۶ | `chemistry.cns_mpo_mw` | مؤلفهٔ جرم مولکولی در امتیاز عصبی | بدون تابع پیش‌فرض |
| ۱۷ | `chemistry.cns_mpo_tpsa` | مؤلفهٔ سطح قطبی در امتیاز عصبی | بدون تابع پیش‌فرض |
| ۱۸ | `chemistry.cns_mpo_hbd` | مؤلفهٔ دهنده‌های هیدروژنی در امتیاز عصبی | بدون تابع پیش‌فرض |
| ۱۹ | `chemistry.cns_mpo4` | جمع چهار مؤلفهٔ امتیاز عصبی | در فرمول |
| ۲۰ | `chemistry.n_alerts_pains` | شمار هشدارهای تداخل در سنجش | ثابت |
| ۲۱ | `chemistry.n_alerts_brenk` | شمار هشدارهای ساختاری برنک | در فرمول |
| ۲۲ | `chemistry.n_alerts_nih` | شمار هشدارهای ساختاری فهرست NIH | در فرمول |
| ۲۳ | `chemistry.metabolite_max_sim` | بیشترین شباهت به یک متابولیت مرجع | در فرمول |
| ۲۴ | `chemistry.metabolite_top5_mean_sim` | میانگین شباهت به پنج متابولیت نزدیک | در فرمول |

### فیزیک

| ردیف | نام کامل در اجرا | توضیح | وضعیت در هر دو فرمول |
|---|---|---|---|
| ۲۵ | `physics.rdkit_strain_n_conformers` | تعداد آرایش‌های فضایی متمایز و همگرا | در فرمول |
| ۲۶ | `physics.rdkit_strain_converged_fraction` | سهم آرایش‌های همگرا | بدون تابع پیش‌فرض |
| ۲۷ | `physics.rdkit_strain_median_kcal` | میانهٔ انرژی تنش نسبت به کمینه | در فرمول |
| ۲۸ | `physics.rdkit_strain_max_kcal` | بیشترین انرژی تنش نسبت به کمینه | در فرمول |
| ۲۹ | `physics.rdkit_strain_rgyr_angstrom` | شعاع ژیراسیون | در فرمول |
| ۳۰ | `physics.rdkit_strain_npr1` | نسبت نرمال‌شدهٔ اول ممان‌های لختی | در فرمول |
| ۳۱ | `physics.rdkit_strain_npr2` | نسبت نرمال‌شدهٔ دوم ممان‌های لختی | در فرمول |
| ۳۲ | `physics.rdkit_strain_pbf_angstrom` | میزان فاصله از صفحهٔ برازش‌شده | در فرمول |
| ۳۳ | `physics.rdkit_strain_n_unspecified_stereo` | تعداد مراکز با وضعیت فضایی نامشخص | بدون تابع پیش‌فرض |
| ۳۴ | `physics.mace_n_conformers` | تعداد آرایش‌های ارزیابی‌شده با مدل | بدون تابع پیش‌فرض |
| ۳۵ | `physics.mace_strain_median_kcal` | میانهٔ انرژی تنش مدل | در فرمول |
| ۳۶ | `physics.mace_strain_max_kcal` | بیشترین انرژی تنش مدل | در فرمول |
| ۳۷ | `physics.mace_mmff_gap_kcal` | اختلاف انرژی دو آرایش کمینه از دید مدل | در فرمول |

### زیست‌شناسی

| ردیف | نام کامل در اجرا | توضیح | وضعیت در هر دو فرمول |
|---|---|---|---|
| ۳۸ | `biology.boltz2_affinity_pred_value` | برآورد عددی میل اتصال | در فرمول |
| ۳۹ | `biology.boltz2_affinity_probability_binary` | احتمال پیش‌بینی‌شدهٔ اتصال | در فرمول |
| ۴۰ | `biology.boltz2_confidence_score` | اطمینان کلی مدل به پیش‌بینی ساختار | در فرمول |
| ۴۱ | `biology.boltz2_iptm` | اطمینان به آرایش نسبی اجزا | در فرمول |
| ۴۲ | `biology.boltz2_ligand_iptm` | اطمینان به آرایش لیگاند در کمپلکس | در فرمول |
| ۴۳ | `biology.boltz2_complex_iplddt` | اطمینان موضعی در سطح تماس کمپلکس | در فرمول |

## حدود تفسیر

- در شیمی، بعضی امتیازها اطلاعات چند توصیفگر را خلاصه می‌کنند. تعداد ستون‌ها را نمی‌توان تعداد شواهد مستقل در نظر گرفت.
- تنش گزارش‌شده در فیزیک به آرایش‌های خود مولکول مربوط است. به‌تنهایی اطلاعات اتصال به گیرنده را نمی‌دهد.
- دو ویژگی اول بخش زیستی برآورد اتصال‌اند. چهار ویژگی دیگر به اطمینان ساختاری مربوط‌اند. برای یک نمونه در DRD2 خروجی زیستی به دست نیامد.
- این ۴۳ ستون شامل اندازه‌گیری مستقیمِ اثر عملکردی، مواجههٔ بافتی یا ایمنی جامع نیستند. نتایج مربوط به برچسب‌های دیگر نسخهٔ اول در [گزارش مقایسه‌ها](../results/fingerprint_baselines/summary.md) جداگانه در دسترس‌اند.
