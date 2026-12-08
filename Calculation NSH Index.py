import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os

# ==========================================
# Q1 Journal Plotting Style Configuration (Nature/Science Standards)
# ==========================================
# ==========================================
# Q1 Journal Plotting Style Configuration (Nature/Science Standards)
# ==========================================
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 9,
    'axes.linewidth': 1.0,
    'axes.labelsize': 10,
    'axes.titlesize': 11,
    'axes.titleweight': 'bold',
    'xtick.labelsize': 9,
    'ytick.labelsize': 9,
    'xtick.major.width': 1.0,
    'ytick.major.width': 1.0,
    'lines.linewidth': 1.2,
    'pdf.fonttype': 42,  # Embed true fonts in PDF (Crucial for Q1 journals)
    'ps.fonttype': 42,
    'svg.fonttype': 'none'
})

# ۱. تعریف مسیرهای ورودی و خروجی
input_path = r"G:\Paper\Functional Trait Responses of Soil Nematode Communities\data\Nematode_shahid Afzal_indices_output_readwide.xlsx"
output_dir = r"G:\Paper\Functional Trait Responses of Soil Nematode Communities\data\NSH"

os.makedirs(output_dir, exist_ok=True)

# بارگذاری داده‌ها
df = pd.read_excel(input_path)

# ۲. تابع امتیازدهی شاخص NSH
def calculate_nsh_score(row):
    score = 0
    if row['MI'] >= 3.5: score += 5
    elif row['MI'] >= 3.0: score += 4
    elif row['MI'] >= 2.5: score += 3
    elif row['MI'] >= 2.0: score += 2
    else: score += 1
        
    if 2.0 <= row['PPI'] < 2.5: score += 5
    elif 4.0 <= row['PPI'] <= 5.0: score += 4
    elif 3.5 <= row['PPI'] < 4.0: score += 3
    elif 3.0 <= row['PPI'] < 3.5: score += 2
    else: score += 1 
        
    for col in ['EI', 'SI']:
        if row[col] >= 80: score += 5
        elif row[col] >= 60: score += 4
        elif row[col] >= 40: score += 3
        elif row[col] >= 20: score += 2
        else: score += 1
            
    if row['BI'] >= 80: score += 1
    elif row['BI'] >= 60: score += 2
    elif row['BI'] >= 40: score += 3
    elif row['BI'] >= 20: score += 4
    else: score += 5
        
    if row['Total_N'] > 2000: score += 5
    elif row['Total_N'] >= 1000: score += 4
    elif row['Total_N'] >= 500: score += 3
    elif row['Total_N'] >= 200: score += 2
    else: score += 1

    return score

# ۳. محاسبه نمرات
df['NSH_Raw_Score'] = df.apply(calculate_nsh_score, axis=1)
grouped_nsh = df.groupby('Urbanization')['NSH_Raw_Score'].mean().reset_index()

min_possible = 6
max_possible = 30
grouped_nsh['NSH_Scale_1_to_5'] = 1 + ((grouped_nsh['NSH_Raw_Score'] - min_possible) / (max_possible - min_possible)) * 4

# --- اضافه کردن ستون‌های NSH به دیتای اصلی ---

# ۱. محاسبه نمره مقیاس‌بندی شده برای تک‌تک ردیف‌ها (نه فقط گروه‌بندی شده)
df['NSH_Scale_1_to_5'] = 1 + ((df['NSH_Raw_Score'] - min_possible) / (max_possible - min_possible)) * 4

# ۲. تعریف مسیر ذخیره فایل اکسل جدید
output_file_path = os.path.join(output_dir, "Updated_Nematode_Data_with_NSH.xlsx")

# ۳. ذخیره دیتای نهایی در اکسل
df.to_excel(output_file_path, index=False)

print(f"✅ فایل اکسل جدید با ستون‌های NSH در مسیر زیر ذخیره شد:\n{output_file_path}")
# ذخیره داده‌های محاسباتی
grouped_nsh.to_excel(os.path.join(output_dir, "NSH_Urbanization_Results.xlsx"), index=False)

# رنگ‌های استاندارد علمی (کوررنگی‌دوست / Colorblind-friendly)
colors = ['#0072B2', '#D55E00', '#009E73', '#CC79A7', '#F0E442', '#56B4E9', '#E69F00']

# ==========================================
# مدل ۱: پلات گرادیانت تفکیک‌شده (Horizontal Gradient with Triangles)
# ویرایش شده مطابق با استایل NASI_Urbanization_Plot_All
# ==========================================
n_groups = len(grouped_nsh)

# افزایش عرض و کاهش شدید ارتفاع (ارتفاع 1.2)
fig_width = max(5.0, 2.5 * n_groups) 
fig1, axes1 = plt.subplots(nrows=1, ncols=n_groups, figsize=(fig_width, 1.2))
if n_groups == 1: axes1 = [axes1]

cmap = plt.get_cmap('RdYlGn')
gradient = np.linspace(0, 1, 256).reshape(1, -1)

for idx, (ax, (_, row)) in enumerate(zip(axes1, grouped_nsh.iterrows())):
    val = row['NSH_Scale_1_to_5']
    label = str(row['Urbanization'])
    
    # مستطیل نازک (بازه 0 تا 0.1) که کاملاً روی محور X خوابیده است
    # بازه X برای NSH بین 1 تا 5 تنظیم شده است
    ax.imshow(gradient, aspect='auto', cmap=cmap, extent=[1, 5, 0.0, 0.1], alpha=0.85)
    
    # استفاده از مثلث رو به پایین با سایز 8 مماس با مستطیل
    ax.plot(val, 0.12, marker='v', markersize=8, color=colors[idx % len(colors)], 
            markeredgecolor='black', markeredgewidth=1.0, clip_on=False, zorder=3)
    
    # قرار دادن عدد میانگین چسبیده به نشانگر
    ax.text(val, 0.19, f"{val:.2f}", ha='center', va='bottom', fontsize=9, fontweight='bold', color='black')
    
    # عنوان با کمترین فاصله (pad=3)
    ax.set_title(label, pad=3, fontsize=9, fontweight='bold')
    
    # محدود کردن محورها برای فشرده‌سازی
    ax.set_xlim(0.5, 5.5)  # ایجاد حاشیه در طرفین نوار 1 تا 5
    ax.set_ylim(0, 0.3)
    ax.set_xticks([1, 2, 3, 4, 5])
    ax.set_yticks([])
    
    # حذف خطوط اضافی و چسباندن محور X به پایه مستطیل
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_visible(False)
    ax.spines['bottom'].set_linewidth(1.0)
    ax.spines['bottom'].set_position(('data', 0))
    
    # کاهش فاصله اعداد اسکیل به خط
    ax.tick_params(axis='x', direction='out', length=3, pad=1)

# عنوان اصلی زیر همه نمودارها (مشابه استایل NASI)
fig_title = "NSH Score (Scale: 1 to 5)"
fig1.text(0.5, -0.25, fig_title, ha='center', va='bottom', fontsize=9)

plt.tight_layout(pad=0.5)
fig1.savefig(os.path.join(output_dir, "Model_1_Gradient_Triangles.pdf"), format='pdf', dpi=1200, bbox_inches='tight')
fig1.savefig(os.path.join(output_dir, "Model_1_Gradient_Triangles.png"), format='png', dpi=1200, bbox_inches='tight')
plt.close(fig1) # جلوگیری از نمایش

# ==========================================
# مدل ۲: نمودار مقایسه‌ای یکپارچه افقی (Cleveland Dot Plot)
# ==========================================
fig2, ax2 = plt.subplots(figsize=(6, max(3, n_groups * 0.6)))

urban_labels = grouped_nsh['Urbanization'].astype(str).tolist()
nsh_values = grouped_nsh['NSH_Scale_1_to_5'].tolist()
y_pos = np.arange(len(urban_labels))

# رسم خطوط راهنمای افقی کم‌رنگ
for y in y_pos:
    ax2.axhline(y, color='gray', linestyle='--', linewidth=0.5, alpha=0.5, zorder=1)

# رسم مثلث‌های مقایسه‌ای (^)
for i in range(len(y_pos)):
    ax2.plot(nsh_values[i], y_pos[i], marker='^', markersize=10, 
             color=colors[i % len(colors)], markeredgecolor='black', markeredgewidth=1.0, zorder=3)
    # درج عدد کنار مثلث
    ax2.text(nsh_values[i] + 0.15, y_pos[i], f"{nsh_values[i]:.2f}", va='center', fontsize=9, fontweight='bold')

ax2.set_yticks(y_pos)
ax2.set_yticklabels(urban_labels)
ax2.set_xlabel("Nematode Soil Health (NSH) Index")
ax2.set_xlim(0.5, 5.5)
ax2.set_xticks([1, 2, 3, 4, 5])

ax2.spines['top'].set_visible(False)
ax2.spines['right'].set_visible(False)
ax2.spines['left'].set_linewidth(1.0)
ax2.spines['bottom'].set_linewidth(1.0)
ax2.tick_params(direction='out', length=4)

fig2.tight_layout()
fig2.savefig(os.path.join(output_dir, "Model_2_Cleveland_Comparison.pdf"), format='pdf', dpi=1200, bbox_inches='tight')
fig2.savefig(os.path.join(output_dir, "Model_2_Cleveland_Comparison.png"), format='png', dpi=1200, bbox_inches='tight')
plt.close(fig2)

# ==========================================
# مدل ۳: نمودار مینیمال عمودی (Vertical Lollipop / Point Plot)
# ==========================================
fig3, ax3 = plt.subplots(figsize=(max(4, n_groups * 1.0), 4))

x_pos = np.arange(len(urban_labels))

for i in range(len(x_pos)):
    # رسم خط اتصال عمودی
    ax3.vlines(x=x_pos[i], ymin=1, ymax=nsh_values[i], color='gray', linewidth=1.2, zorder=1)
    # رسم مثلث سربالا
    ax3.plot(x_pos[i], nsh_values[i], marker='^', markersize=12, 
             color=colors[i % len(colors)], markeredgecolor='black', markeredgewidth=1.0, zorder=3)
    # درج عدد بالای مثلث
    ax3.text(x_pos[i], nsh_values[i] + 0.2, f"{nsh_values[i]:.2f}", ha='center', fontsize=9, fontweight='bold')

ax3.set_xticks(x_pos)
ax3.set_xticklabels(urban_labels)
ax3.set_ylabel("NSH Index Score")
ax3.set_ylim(1, 5.5)
ax3.set_yticks([1, 2, 3, 4, 5])

ax3.spines['top'].set_visible(False)
ax3.spines['right'].set_visible(False)
ax3.spines['bottom'].set_linewidth(1.0)
ax3.spines['left'].set_linewidth(1.0)
ax3.tick_params(direction='out', length=4)

fig3.tight_layout()
fig3.savefig(os.path.join(output_dir, "Model_3_Vertical_PointPlot.pdf"), format='pdf', dpi=1200, bbox_inches='tight')
fig3.savefig(os.path.join(output_dir, "Model_3_Vertical_PointPlot.png"), format='png', dpi=1200, bbox_inches='tight')
plt.close(fig3)

print("✅ پردازش پایان یافت. ۳ مدل نمودار حرفه‌ای (PDF و PNG با کیفیت ۱۲۰۰ dpi) در پوشه NSH ذخیره شدند.")