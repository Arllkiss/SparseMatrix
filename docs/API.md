# Описание функций библиотеки

Все функции, кроме `free_matrix` и `status_text`, возвращают код
`matrix_status`. Значение `STATUS_OK` означает успех, остальные коды
описывают ошибку (текст кода возвращает `status_text`). Результат
операции передаётся через последний параметр-указатель.

## Типы (`include/matrix_types.h`)

| Тип | Назначение |
|---|---|
| `sparse_matrix` | матрица в формате CSR: `values`, `col_index`, `row_start` и размеры |
| `matrix_status` | код состояния: `STATUS_OK`, ошибки аргумента, памяти, размера и т. д. |
| `memory_info` | объём обычной матрицы и структуры CSR в байтах, экономия в % |
| `generator_config` | доля ненулевых элементов и начальное число генератора |

## Служебные функции (`include/matrix_service.h`)

| Функция | Что делает |
|---|---|
| `create_matrix` | создаёт пустую матрицу m × n с массивами на `capacity` элементов |
| `free_matrix` | освобождает матрицу и записывает `NULL` в указатель |
| `reserve_capacity` | увеличивает массивы `values` и `col_index` |
| `validate_matrix` | проверяет, что структура CSR не нарушена |
| `compress_matrix` | сжимает обычную матрицу (массив по строкам) в CSR |
| `decompress_matrix` | восстанавливает обычную матрицу из CSR |
| `count_nonzero` | возвращает число ненулевых элементов |
| `calculate_memory` | считает память обычной матрицы, CSR и экономию |
| `get_element` | возвращает элемент (row, col), для нехранимого – 0 |
| `set_element` | вставляет, заменяет или удаляет элемент |
| `generate_matrix` | создаёт случайную разреженную матрицу |
| `print_matrix` | печатает матрицу в обычном виде |
| `print_csr` | печатает массивы `values`, `col_index`, `row_start` |
| `status_text` | возвращает текст кода состояния |

## Математические функции (`include/matrix_math.h`)

Операции работают прямо с форматом CSR и не восстанавливают обычную
матрицу.

| Функция | Что делает |
|---|---|
| `transpose_matrix` | транспонирование |
| `add_matrices` | сложение матриц одного размера |
| `multiply_matrices` | умножение (число столбцов A равно числу строк B) |
| `inverse_matrix` | обращение, пока заглушка (`STATUS_NOT_IMPLEMENTED`) |
| `matrix_rank` | ранг, пока заглушка (`STATUS_NOT_IMPLEMENTED`) |

## Пример использования

```c
#include <stdio.h>
#include "matrix_service.h"
#include "matrix_math.h"

int main(void)
{
    const double dense[2 * 3] = { 1, 0, 2,
                                  0, 0, 3 };
    sparse_matrix *a = NULL, *t = NULL;

    if (compress_matrix(dense, 2, 3, &a) != STATUS_OK)
        return 1;
    print_csr(a, stdout);

    matrix_status st = transpose_matrix(a, &t);
    if (st != STATUS_OK)
        printf("%s\n", status_text(st));
    else
        print_matrix(t, stdout);

    free_matrix(&a);
    free_matrix(&t);
    return 0;
}
```

Вывод программы:

```
  values     = (1, 2, 3)
  col_index  = (0, 2, 2)
  row_start  = (0, 2, 3)
        1        0
        0        0
        2        3
```
