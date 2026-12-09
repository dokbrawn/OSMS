Сборка: latexmk -xelatex 0_main.tex
Или два-три запуска xelatex 0_main.tex.
Исходный lab5.c не изменён. Результаты получены на Linux с glibc.
Проверка: gcc -std=c11 -Wall -Wextra -Wpedantic -Werror -fsanitize=address,undefined -g listings/lab5.c -o lab5 && ./lab5
images/console.png — визуализация фактического текстового вывода, не снимок экрана пользователя.
QR-код использует адрес из предоставленной переписки; существование каталога репозитория не проверено. При необходимости заменить URL в sections/8_repo.tex и QR-код.
Преподаватель на титуле указан по предоставленному шаблону предыдущей работы.
