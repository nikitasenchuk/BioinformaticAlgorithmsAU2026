# Домашнее задание №2. Поиск регуляторных мотивов

## Реализация

В файле `motifs.py` реализованы функции:

- `score` — число несовпадений мотивов с консенсусом;
- `profile_with_pseudocounts` — профиль с псевдосчётчиками +1;
- `profile_probability` — вероятность k-мера по профилю;
- `profile_most_probable_kmer` — первый наиболее вероятный k-мер;
- `greedy_motif_search` — жадный поиск мотивов с псевдосчётчиками.

При равных вероятностях выбирается первый k-мер. При равных значениях Score сохраняется ранее найденный набор мотивов.

## Проверка на Rosalind

| Задача | Результат |
|---|---|
| [BA2C — Profile-most Probable k-mer](https://rosalind.info/problems/ba2c/) | Accepted |
| [BA2E — Greedy Motif Search with Pseudocounts](https://rosalind.info/problems/ba2e/) | Accepted |

## Результат BA2E

Использован персональный входной набор Rosalind: `k = 12`, число последовательностей `t = 25`.

Найденные мотивы, по одному для каждой последовательности в исходном порядке:

```text
GTAACGGACTTA
GAGAAGGACTTA
GCGAGGCACTTA
GGAATGGACTTA
GCTATGCACTTA
GCGATGTACTTA
GTAAGGGACTTA
GATACGAACTTA
GTCAAGTACTTA
GCTATGCACTTA
GGGAAGGACTTA
GCTACGGACTTA
GCGACGAACTTA
GATAGGAACTTA
GCGAGGTACTTA
GATACGTACTTA
GGTACGGACTTA
GCTATGTACTTA
GATAGGCACTTA
GGAACGGACTTA
GTAAGGAACTTA
GGCATGTACTTA
GCCAGGGACTTA
GCCATGGACTTA
GAGAAGTACTTA
```

**Score:** 64.

## Зачем используются pseudocounts?

Псевдосчётчики предотвращают появление нулевых вероятностей для нуклеотидов, которые не встретились в выбранных мотивах на определённой позиции. Без них один такой нуклеотид обнулял бы вероятность всего k-мера. При добавлении единицы к каждому из четырёх счётчиков знаменатель становится равным `t + 4`, поэтому сумма вероятностей в каждом столбце остаётся равной единице.

## Почему GreedyMotifSearch не гарантирует глобально оптимальный результат?

Алгоритм выбирает очередной мотив по профилю уже выбранных мотивов и не пересматривает предыдущие решения внутри текущего прохода. Локально наиболее вероятный k-мер может привести к менее удачному итоговому набору. Перебор стартовых k-меров первой последовательности расширяет поиск, но не охватывает все возможные комбинации мотивов.

## Запуск

Команды выполняются из корня репозитория:

```bash
python3 HW2/run_rosalind.py ba2c HW2/inputs/ba2c.txt -o HW2/outputs/ba2c_answer.txt
python3 HW2/run_rosalind.py ba2e HW2/inputs/ba2e.txt -o HW2/outputs/ba2e_answer.txt
```

Запуск локальных тестов:

```bash
cd HW2
python3 -m unittest discover -s tests -v
```
