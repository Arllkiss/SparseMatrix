/**
 * @file main.c
 * @brief Консольное приложение для проверки библиотеки разреженных матриц.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#include <windows.h>
#endif

#include "matrix_service.h"
#include "matrix_math.h"

#define MAX_KEYBOARD_SIZE  10          /* размер при вводе с клавиатуры  */
#define MAX_RANDOM_SIZE    20000       /* размер случайной матрицы       */
#define MAX_RANDOM_NONZERO 20000000.0  /* предел ненулевых элементов     */
#define MAX_DENSE_ELEMENTS 10000000.0  /* предел для декомпрессии        */
#define PRINT_LIMIT        12          /* до этого размера печать целиком */
#define LINE_LENGTH        1024

/* ------------------------------------------------------------------ */
/*  Ввод с проверкой                                                    */
/* ------------------------------------------------------------------ */

/** Читает строку с клавиатуры. Возвращает 0, если ввод закончился. */
static int read_line(const char *prompt, char *line)
{
    printf("%s", prompt);
    fflush(stdout);
    if (fgets(line, LINE_LENGTH, stdin) == NULL) {
        return 0;
    }
    line[strcspn(line, "\r\n")] = '\0';
    return 1;
}

/** Читает целое число из диапазона [min_value, max_value]. */
static int read_integer(const char *prompt, long long min_value,
                        long long max_value, long long *value_out)
{
    char line[LINE_LENGTH];
    while (read_line(prompt, line)) {
        char *end = NULL;
        long long value = strtoll(line, &end, 10);
        if (end != line && *end == '\0' && value >= min_value &&
            value <= max_value) {
            *value_out = value;
            return 1;
        }
        printf("Ошибка: введите целое число от %lld до %lld.\n",
               min_value, max_value);
    }
    return 0;
}

/** Читает вещественное число из диапазона [min_value, max_value]. */
static int read_real(const char *prompt, double min_value, double max_value,
                     double *value_out)
{
    char line[LINE_LENGTH];
    while (read_line(prompt, line)) {
        char *end = NULL;
        double value = strtod(line, &end);
        if (end != line && *end == '\0' && value >= min_value &&
            value <= max_value) {
            *value_out = value;
            return 1;
        }
        printf("Ошибка: введите число от %g до %g.\n", min_value, max_value);
    }
    return 0;
}

/** Разбирает строку из ровно count вещественных чисел. */
static int parse_row(const char *line, double *row_values, size_t count)
{
    const char *cursor = line;
    for (size_t index = 0; index < count; index++) {
        char *end = NULL;
        row_values[index] = strtod(cursor, &end);
        if (end == cursor) {
            return 0;
        }
        cursor = end;
    }
    while (*cursor == ' ' || *cursor == '\t') {
        cursor++;
    }
    return *cursor == '\0';
}

/* ------------------------------------------------------------------ */
/*  Вывод                                                               */
/* ------------------------------------------------------------------ */

/** Печатает матрицу целиком (если она небольшая) или кратко. */
static void show_matrix(const char *name, const sparse_matrix *mat)
{
    if (mat == NULL) {
        printf("Матрица %s не создана.\n", name);
        return;
    }
    printf("Матрица %s: %zu x %zu, ненулевых элементов: %zu\n",
           name, mat->row_count, mat->col_count, mat->nonzero_count);
    if (mat->row_count <= PRINT_LIMIT && mat->col_count <= PRINT_LIMIT) {
        print_matrix(mat, stdout);
        printf("Сжатое представление (CSR):\n");
        print_csr(mat, stdout);
    } else {
        printf("(матрица большая, выводятся только сведения о ней)\n");
    }
}

/** Печатает сообщение об ошибке, если status не STATUS_OK. */
static int report(const char *action, matrix_status status)
{
    printf("%s: %s\n", action, status_text(status));
    return status == STATUS_OK;
}

/** Заменяет матрицу новой; старая освобождается. */
static void replace_matrix(sparse_matrix **target, sparse_matrix *mat_new)
{
    free_matrix(target);
    *target = mat_new;
}

/* ------------------------------------------------------------------ */
/*  Пункты меню                                                         */
/* ------------------------------------------------------------------ */

/** Ввод матрицы с клавиатуры в обычном виде и её сжатие. */
static void input_matrix(const char *name, sparse_matrix **target)
{
    long long row_count = 0, col_count = 0;
    char prompt[64];
    if (!read_integer("Число строк m: ", 1, MAX_KEYBOARD_SIZE, &row_count) ||
        !read_integer("Число столбцов n: ", 1, MAX_KEYBOARD_SIZE,
                      &col_count)) {
        return;
    }
    double *dense = malloc((size_t)(row_count * col_count) * sizeof(double));
    if (dense == NULL) {
        printf("Не хватило памяти.\n");
        return;
    }
    printf("Вводите строки матрицы, по %lld чисел через пробел.\n",
           col_count);
    char line[LINE_LENGTH];
    int complete = 1;
    for (long long row = 0; complete && row < row_count; row++) {
        snprintf(prompt, sizeof prompt, "Строка %lld: ", row + 1);
        int accepted = 0;
        while (!accepted && (complete = read_line(prompt, line)) != 0) {
            accepted = parse_row(line, dense + row * col_count,
                                 (size_t)col_count);
            if (!accepted) {
                printf("Ошибка: нужно ровно %lld чисел.\n", col_count);
            }
        }
    }
    if (complete) {
        sparse_matrix *mat_new = NULL;
        matrix_status status = compress_matrix(dense, (size_t)row_count,
                                               (size_t)col_count, &mat_new);
        if (report("Сжатие матрицы", status)) {
            replace_matrix(target, mat_new);
            show_matrix(name, *target);
        }
    }
    free(dense);
}

/** Создание случайной квадратной матрицы заданной плотности. */
static void random_matrix(sparse_matrix **target)
{
    long long size = 0;
    double percent = 0.0;
    if (!read_integer("Размер n (матрица n x n): ", 1, MAX_RANDOM_SIZE,
                      &size) ||
        !read_real("Плотность, % (от 0.001 до 100): ", 0.001, 100.0,
                   &percent)) {
        return;
    }
    if (percent / 100.0 * (double)size * (double)size > MAX_RANDOM_NONZERO) {
        printf("Слишком много ненулевых элементов, уменьшите размер "
               "или плотность.\n");
        return;
    }
    generator_config config = { percent / 100.0, 12345u };
    sparse_matrix *mat_new = NULL;
    if (report("Создание случайной матрицы",
               generate_matrix((size_t)size, (size_t)size, config,
                               &mat_new))) {
        replace_matrix(target, mat_new);
        show_matrix("A", *target);
    }
}

/** Декомпрессия: восстановление обычного вида матрицы. */
static void decompress_demo(const sparse_matrix *mat)
{
    if (mat == NULL) {
        printf("Матрица A не создана.\n");
        return;
    }
    if ((double)mat->row_count * (double)mat->col_count > MAX_DENSE_ELEMENTS) {
        printf("Обычный вид занял бы %.0f МБ — слишком много. Именно поэтому "
               "матрица хранится в CSR.\n",
               (double)mat->row_count * (double)mat->col_count *
                   sizeof(double) / 1048576.0);
        return;
    }
    double *dense = NULL;
    if (report("Декомпрессия", decompress_matrix(mat, &dense))) {
        if (mat->row_count <= PRINT_LIMIT && mat->col_count <= PRINT_LIMIT) {
            for (size_t row = 0; row < mat->row_count; row++) {
                for (size_t col = 0; col < mat->col_count; col++) {
                    printf("%9.3g", dense[row * mat->col_count + col]);
                }
                printf("\n");
            }
        }
        printf("Обычный массив занимает %zu байт.\n",
               mat->row_count * mat->col_count * sizeof(double));
    }
    free(dense);
}

/** Чтение одного индекса (строки или столбца) матрицы. */
static int read_index(const char *prompt, size_t count, size_t *index_out)
{
    long long value = 0;
    if (!read_integer(prompt, 1, (long long)count, &value)) {
        return 0;
    }
    *index_out = (size_t)(value - 1);       /* пользователь считает с 1 */
    return 1;
}

static void get_demo(const sparse_matrix *mat)
{
    size_t row = 0, col = 0;
    double value = 0.0;
    if (mat == NULL) {
        printf("Матрица A не создана.\n");
    } else if (read_index("Номер строки: ", mat->row_count, &row) &&
               read_index("Номер столбца: ", mat->col_count, &col) &&
               report("Получение элемента",
                      get_element(mat, row, col, &value))) {
        printf("A[%zu][%zu] = %g\n", row + 1, col + 1, value);
    }
}

static void set_demo(sparse_matrix *mat)
{
    size_t row = 0, col = 0;
    double value = 0.0;
    if (mat == NULL) {
        printf("Матрица A не создана.\n");
    } else if (read_index("Номер строки: ", mat->row_count, &row) &&
               read_index("Номер столбца: ", mat->col_count, &col) &&
               read_real("Новое значение: ", -1e300, 1e300, &value) &&
               report("Изменение элемента",
                      set_element(mat, row, col, value))) {
        show_matrix("A", mat);
    }
}

static void memory_demo(const sparse_matrix *mat)
{
    memory_info info;
    if (report("Расчёт памяти", calculate_memory(mat, &info))) {
        printf("  обычная матрица : %14zu байт\n", info.dense_bytes);
        printf("  формат CSR      : %14zu байт\n", info.sparse_bytes);
        printf("  экономия памяти : %13.2f %%\n", info.saving_percent);
        if (info.saving_percent < 0.0) {
            printf("  Для этой матрицы сжатие невыгодно: "
                   "ненулевых элементов слишком много.\n");
        }
    }
}

int main(void)
{
#ifdef _WIN32
    SetConsoleOutputCP(CP_UTF8);    /* русский текст в консоли Windows */
    SetConsoleCP(CP_UTF8);
#endif
    sparse_matrix *mat_a = NULL;
    sparse_matrix *mat_b = NULL;
    long long choice = -1;

    while (choice != 0) {
        printf("\n===== Разреженные матрицы (формат CSR) =====\n"
               " 1. Ввести матрицу A с клавиатуры   2. Ввести матрицу B\n"
               " 3. Случайная матрица A             4. Вывести A и B\n"
               " 5. Декомпрессия A                  6. Получить элемент A\n"
               " 7. Изменить элемент A              8. Число ненулевых в A\n"
               " 9. Сравнить объём памяти A        10. Транспонировать A\n"
               "11. Сложить A + B                  12. Умножить A * B\n"
               "13. Обратная матрица A             14. Ранг матрицы A\n"
               " 0. Выход\n");
        if (!read_integer("Выбор: ", 0, 14, &choice)) {
            break;
        }
        printf("\n");

        sparse_matrix *mat_result = NULL;
        size_t count = 0;
        switch (choice) {
        case 1:  input_matrix("A", &mat_a); break;
        case 2:  input_matrix("B", &mat_b); break;
        case 3:  random_matrix(&mat_a); break;
        case 4:  show_matrix("A", mat_a); show_matrix("B", mat_b); break;
        case 5:  decompress_demo(mat_a); break;
        case 6:  get_demo(mat_a); break;
        case 7:  set_demo(mat_a); break;
        case 8:
            if (report("Подсчёт ненулевых", count_nonzero(mat_a, &count))) {
                printf("Ненулевых элементов: %zu\n", count);
            }
            break;
        case 9:  memory_demo(mat_a); break;
        case 10:
            if (report("Транспонирование",
                       transpose_matrix(mat_a, &mat_result))) {
                show_matrix("A^T", mat_result);
            }
            break;
        case 11:
            if (report("Сложение", add_matrices(mat_a, mat_b, &mat_result))) {
                show_matrix("A + B", mat_result);
            }
            break;
        case 12:
            if (report("Умножение",
                       multiply_matrices(mat_a, mat_b, &mat_result))) {
                show_matrix("A * B", mat_result);
            }
            break;
        case 13: report("Обратная матрица", inverse_matrix(mat_a, &mat_result));
                 break;
        case 14: report("Ранг матрицы", matrix_rank(mat_a, &count)); break;
        default: break;
        }
        free_matrix(&mat_result);
    }

    free_matrix(&mat_a);
    free_matrix(&mat_b);
    return 0;
}
