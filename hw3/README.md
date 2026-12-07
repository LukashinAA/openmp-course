# ДЗ3. Уравнение теплопроводности

Вариант 8. Для сборки и проверки из каталога ДЗ3 выполните `make all test`.

```sh
./build/heat 8 conv 32
./build/heat 8 stability
OMP_NUM_THREADS=4 ./build/heat 8 B strong 50
OMP_DYNAMIC=FALSE OMP_PROC_BIND=FALSE make bench review-bench overhead THREADS=1,2,4,8,9,10
make plots
```

`make tsan` использует Clang с libomp. Замеры, графики и аудит разобраны в [отчёте](REPORT.md).
