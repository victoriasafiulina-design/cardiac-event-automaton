cardiac-event-automaton
Исходный код на языке Python для воспроизведения расчётов и иллюстраций к статье:
Гонотков М. А., Сафиулина В. Ф. Асимптотическая редукция феноменологической модели кардиомиоцита к событийному клеточному автомату для моделирования аритмий (2026).
Состав репозитория
1. fig1_scheme.py — построение блок-схемы асимптотической редукции (рис. 1, сохраняет fig_scheme.png).
2. fig2_convergence.py — проверка асимптотической сходимости длительности потенциала действия APD и латентного периода при уменьшении малого параметра от 0,08 до 0,01 в протоколе парной стимуляции S1-S2 (рис. 2, табл. 2, сохраняет fig_2_convergence.png).
3. fig3_restitution.py — расчёт предельных кривых APD(DI) и латентного периода при малом параметре 0,04 и сопоставление с экспериментальными данными для миокарда желудочков человека и волокон собаки (рис. 3, табл. 3 и 4, сохраняет fig_3_restitution_validation.png).
4. fig4_1d_fiber.py — моделирование проведения возбуждения в одномерном волокне из 25 клеток: проведение 1:1 при цикле 500 мс, электрический альтернанс при цикле 330 мс и функциональная блокада 2:1 при цикле 305 мс (рис. 4, табл. 6, сохраняет fig_4_1d_fiber.png).
5. fig5_2d_arrhythmias.py — моделирование четырёх сценариев на двумерной сетке 300 на 300 узлов: блокада на ишемической полосе, анатомический ротор повторного входа, функциональная блокада 2:1 при действии антиаритмического препарата III класса и купирование возбуждения (рис. 5, сохраняет fig_5_2d_scenarios_bw.png).
6. requirements.txt — список необходимых библиотек (numpy, matplotlib).
Запуск
Установите зависимости командой:
pip install -r requirements.txt
Запустите любой скрипт:
python fig1_scheme.py
python fig2_convergence.py
python fig3_restitution.py
python fig4_1d_fiber.py
python fig5_2d_arrhythmias.py
Каждый скрипт автономен, не требует внешних файлов данных и сохраняет соответствующий рисунок в разрешении 300 dpi в текущую папку.
Финансирование
Работа выполнена в Институте физиологии ФИЦ Коми НЦ УрО РАН в рамках государственного задания FUUU-2022-0068 (2022–2026 гг., рег. номер 122040100036-3).
Python source code reproducing the simulations and figures for the paper:
Gonotkov M. A., Safiulina V. F. Asymptotic reduction of a phenomenological cardiomyocyte model to an event-driven cellular automaton for arrhythmia modeling (2026).
Repository Contents
1. fig1_scheme.py — generates the block diagram of the asymptotic reduction (Fig. 1, saves fig_scheme.png).
2. fig2_convergence.py — verifies the asymptotic convergence of action potential duration APD and activation latency as the small parameter decreases from 0.08 to 0.01 under the S1-S2 paired stimulation protocol (Fig. 2, Table 2, saves fig_2_convergence.png).
3. fig3_restitution.py — computes the limiting curves APD(DI) and activation latency at small parameter 0.04 and compares them with experimental data for human ventricular myocardium and canine cardiac fibers (Fig. 3, Tables 3 and 4, saves fig_3_restitution_validation.png).
4. fig4_1d_fiber.py — simulates excitation propagation in a one-dimensional fiber of 25 cells: 1:1 conduction at 500 ms cycle length, electrical alternans at 330 ms, and 2:1 conduction block at 305 ms (Fig. 4, Table 6, saves fig_4_1d_fiber.png).
5. fig5_2d_arrhythmias.py — simulates four scenarios on a two-dimensional 300 by 300 grid: conduction block at an ischemic strip, anatomical reentry rotor, 2:1 functional block under a class III antiarrhythmic drug, and wave termination (Fig. 5, saves fig_5_2d_scenarios_bw.png).
6. requirements.txt — list of required libraries (numpy, matplotlib).
Usage
Install dependencies:
pip install -r requirements.txt
Run any script:
python fig1_scheme.py
python fig2_convergence.py
python fig3_restitution.py
python fig4_1d_fiber.py
python fig5_2d_arrhythmias.py
Each script is standalone, requires no external data files, and saves the corresponding figure at 300 dpi in the current directory.
Funding
This work was supported by the State Assignment of the Institute of Physiology of Komi Science Centre of the Ural Branch of the Russian Academy of Sciences, project FUUU-2022-0068 (2022–2026, reg. no. 122040100036-3).
