/**
 * @file tests_main.c
 * @brief Тестирование библиотеки и измерение памяти и времени.
 *
 * Программа печатает результаты на экран и в файл results.txt.
 * Все значения в отчёте получены во время запуска, ничего не подставляется.
 */
#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifdef _WIN32
#include <windows.h>
#endif

#include "matrix_service.h"
#include "matrix_math.h"

static FILE *report_file  = NULL;
static int   tests_passed = 0;
static int   tests_failed = 0;

/** Печатает строку на экран и в файл results.txt. */
static void out(const char *format, ...)
{
    va_list args;
    va_start(args, format);
    vprintf(format, args);
    va_end(args);
    if (report_file != NULL) {
        va_start(args, format);
        vfprintf(report_file, format, args);
        va_end(args);
    }
}

/** Выводит результат одного теста: ожидание, факт и итог. */
static void test_result(int number, const char *function, const char *title,
                        const char *expected, const char *actual, int passed)
{
    out("Тест %d. %s\n", number, title);
    out("  Функция:   %s\n", function);
    out("  Ожидается: %s\n", expected);
    out("  Получено:  %s\n", actual);
    out("  Результат: %s\n\n", passed ? "ПРОЙДЕН" : "НЕ ПРОЙДЕН");
    if (passed) {
        tests_passed++;
    } else {
        tests_failed++;
    }
}

/** Сравнивает разреженную матрицу с обычной поэлементно. */
static int equals_dense(const sparse_matrix *mat, const double *dense,
                        size_t row_count, size_t col_count)
{
    if (mat == NULL || mat->row_count != row_count ||
        mat->col_count != col_count || validate_matrix(mat) != STATUS_OK) {
        return 0;
    }
    for (size_t row = 0; row < row_count; row++) {
        for (size_t col = 0; col < col_count; col++) {
            double value = 0.0;
            get_element(mat, row, col, &value);
            if (fabs(value - dense[row * col_count + col]) > 1e-9) {
                return 0;
            }
        }
    }
    return 1;
}

/** Заполняет обычную матрицу случайными целыми 1..9 с плотностью density. */
static void fill_random(double *dense, size_t total, double density,
                        unsigned seed)
{
    srand(seed);
    for (size_t index = 0; index < total; index++) {
        dense[index] = ((double)rand() / RAND_MAX < density)
                           ? (double)(rand() % 9 + 1) : 0.0;
    }
}

/** Записывает массив size_t в строку вида (a, b, c). */
static void format_array(char *buffer, size_t size, const size_t *array,
                         size_t length)
{
    size_t used = (size_t)snprintf(buffer, size, "(");
    for (size_t index = 0; index < length && used < size; index++) {
        used += (size_t)snprintf(buffer + used, size - used,
                                 index == 0 ? "%zu" : ", %zu", array[index]);
    }
    if (used < size) {
        snprintf(buffer + used, size - used, ")");
    }
}

/* Матрица A 4 x 5 из пояснительной записки (строка 3 пустая). */
static const double DENSE_A[4 * 5] = {
    5, 0, 0, 2, 0,
    0, 0, 3, 0, 0,
    0, 0, 0, 0, 0,
    1, 0, 4, 0, 6,
};

/* ================================================================== */
/*  ТЕСТЫ КОРРЕКТНОСТИ                                                 */
/* ================================================================== */

static void run_tests(void)
{
    char expected[256], actual[512], buffer[128];
    sparse_matrix *mat_a = NULL, *mat_b = NULL, *mat_out = NULL;
    double *dense = NULL;
    memory_info info;

    out("==================== ТЕСТЫ КОРРЕКТНОСТИ ====================\n\n");

    /* 1. Матрица из нулей */
    {
        double zeros[3 * 4] = { 0 };
        matrix_status status = compress_matrix(zeros, 3, 4, &mat_a);
        int restored = 0;
        if (status == STATUS_OK && decompress_matrix(mat_a, &dense) ==
                                       STATUS_OK) {
            restored = memcmp(dense, zeros, sizeof zeros) == 0;
        }
        snprintf(actual, sizeof actual, "%s, N = %zu, восстановлена: %s",
                 status_text(status), mat_a ? mat_a->nonzero_count : 0,
                 restored ? "без изменений" : "с ошибкой");
        test_result(1, "compress_matrix, decompress_matrix",
                    "Матрица 3 x 4, все элементы равны нулю",
                    "успешно, N = 0, восстановлена: без изменений", actual,
                    status == STATUS_OK && mat_a->nonzero_count == 0 &&
                        restored);
        free(dense);
        dense = NULL;
        free_matrix(&mat_a);
    }

    /* 2. Разреженная матрица с небольшим числом ненулевых */
    {
        matrix_status status = compress_matrix(DENSE_A, 4, 5, &mat_a);
        char values[128] = "", cols[128] = "", starts[128] = "";
        if (status == STATUS_OK) {
            size_t used = 0;
            for (size_t index = 0; index < mat_a->nonzero_count; index++) {
                used += (size_t)snprintf(values + used, sizeof values - used,
                                         index == 0 ? "(%g" : ", %g",
                                         mat_a->values[index]);
            }
            snprintf(values + used, sizeof values - used, ")");
            format_array(cols, sizeof cols, mat_a->col_index,
                         mat_a->nonzero_count);
            format_array(starts, sizeof starts, mat_a->row_start, 5);
        }
        snprintf(actual, sizeof actual,
                 "values = %s, col_index = %s, row_start = %s",
                 values, cols, starts);
        test_result(2, "compress_matrix",
                    "Матрица A 4 x 5 с шестью ненулевыми элементами",
                    "values = (5, 2, 3, 1, 4, 6), col_index = (0, 3, 2, 0, "
                    "2, 4), row_start = (0, 2, 3, 3, 6)",
                    actual,
                    strcmp(values, "(5, 2, 3, 1, 4, 6)") == 0 &&
                        strcmp(cols, "(0, 3, 2, 0, 2, 4)") == 0 &&
                        strcmp(starts, "(0, 2, 3, 3, 6)") == 0);
        free_matrix(&mat_a);
    }

    /* 3. Матрица с большим количеством ненулевых */
    {
        double full[4 * 4];
        for (size_t index = 0; index < 16; index++) {
            full[index] = (double)(index + 1);
        }
        compress_matrix(full, 4, 4, &mat_a);
        calculate_memory(mat_a, &info);
        snprintf(actual, sizeof actual,
                 "N = %zu, обычная %zu байт, CSR %zu байт, экономия %.1f %%",
                 mat_a->nonzero_count, info.dense_bytes, info.sparse_bytes,
                 info.saving_percent);
        test_result(3, "compress_matrix, calculate_memory",
                    "Плотная матрица 4 x 4, все 16 элементов ненулевые",
                    "N = 16, экономия меньше 0 (сжатие невыгодно)", actual,
                    mat_a->nonzero_count == 16 && info.saving_percent < 0.0);
        free_matrix(&mat_a);
    }

    /* 4. Сжатие и последующая декомпрессия */
    {
        enum { ROWS = 50, COLS = 40 };
        static double source[ROWS * COLS];
        fill_random(source, ROWS * COLS, 0.1, 4);
        compress_matrix(source, ROWS, COLS, &mat_a);
        matrix_status status = decompress_matrix(mat_a, &dense);
        int same = status == STATUS_OK &&
                   memcmp(dense, source, sizeof source) == 0;
        snprintf(actual, sizeof actual,
                 "N = %zu, восстановленная матрица %s исходной",
                 mat_a->nonzero_count, same ? "совпадает с" : "отличается от");
        test_result(4, "compress_matrix, decompress_matrix",
                    "Случайная матрица 50 x 40, плотность 10 %",
                    "восстановленная матрица совпадает с исходной", actual,
                    same);
        free(dense);
        dense = NULL;
        free_matrix(&mat_a);
    }

    /* 5. Сложение матриц */
    {
        double dense_b[4 * 5] = {
            -5, 1, 0, 0, 0,
             0, 0, 2, 0, 0,
             0, 7, 0, 0, 0,
             0, 0, -4, 0, 1,
        };
        double expected_sum[4 * 5];
        for (size_t index = 0; index < 20; index++) {
            expected_sum[index] = DENSE_A[index] + dense_b[index];
        }
        compress_matrix(DENSE_A, 4, 5, &mat_a);
        compress_matrix(dense_b, 4, 5, &mat_b);
        matrix_status status = add_matrices(mat_a, mat_b, &mat_out);
        int same = status == STATUS_OK &&
                   equals_dense(mat_out, expected_sum, 4, 5);
        snprintf(actual, sizeof actual,
                 "%s, N = %zu, результат %s обычным сложением",
                 status_text(status), mat_out ? mat_out->nonzero_count : 0,
                 same ? "совпадает с" : "не совпадает с");
        test_result(5, "add_matrices",
                    "A + B, где 5 + (-5) и 4 + (-4) дают нули",
                    "успешно, N = 6 (нули не хранятся), результат совпадает "
                    "с обычным сложением", actual,
                    same && mat_out->nonzero_count == 6);
        free_matrix(&mat_a);
        free_matrix(&mat_b);
        free_matrix(&mat_out);
    }

    /* 6. Умножение матриц */
    {
        enum { M = 60, K = 40, N = 50 };
        static double dense_left[M * K], dense_right[K * N], product[M * N];
        fill_random(dense_left, M * K, 0.1, 1);
        fill_random(dense_right, K * N, 0.1, 2);
        for (size_t row = 0; row < M; row++) {
            for (size_t col = 0; col < N; col++) {
                double sum = 0.0;
                for (size_t inner = 0; inner < K; inner++) {
                    sum += dense_left[row * K + inner] *
                           dense_right[inner * N + col];
                }
                product[row * N + col] = sum;
            }
        }
        compress_matrix(dense_left, M, K, &mat_a);
        compress_matrix(dense_right, K, N, &mat_b);
        matrix_status status = multiply_matrices(mat_a, mat_b, &mat_out);
        int same = status == STATUS_OK && equals_dense(mat_out, product, M, N);
        snprintf(actual, sizeof actual,
                 "%s, результат %zu x %zu %s обычным умножением",
                 status_text(status), mat_out ? mat_out->row_count : 0,
                 mat_out ? mat_out->col_count : 0,
                 same ? "совпадает с" : "не совпадает с");
        test_result(6, "multiply_matrices",
                    "Случайные матрицы 60 x 40 и 40 x 50, плотность 10 %",
                    "успешно, результат 60 x 50 совпадает с обычным "
                    "умножением", actual, same);
        free_matrix(&mat_a);
        free_matrix(&mat_b);
        free_matrix(&mat_out);
    }

    /* 7. Транспонирование */
    {
        double transposed[5 * 4];
        for (size_t row = 0; row < 4; row++) {
            for (size_t col = 0; col < 5; col++) {
                transposed[col * 4 + row] = DENSE_A[row * 5 + col];
            }
        }
        compress_matrix(DENSE_A, 4, 5, &mat_a);
        matrix_status status = transpose_matrix(mat_a, &mat_out);
        int same = status == STATUS_OK &&
                   equals_dense(mat_out, transposed, 5, 4);
        char starts[128] = "";
        if (status == STATUS_OK) {
            format_array(starts, sizeof starts, mat_out->row_start, 6);
        }
        snprintf(actual, sizeof actual,
                 "%s, размер %zu x %zu, row_start = %s, %s",
                 status_text(status), mat_out ? mat_out->row_count : 0,
                 mat_out ? mat_out->col_count : 0, starts,
                 same ? "совпадает с ожидаемой" : "не совпадает");
        test_result(7, "transpose_matrix",
                    "Транспонирование матрицы A 4 x 5",
                    "успешно, размер 5 x 4, row_start = (0, 2, 2, 4, 5, 6), "
                    "совпадает с ожидаемой", actual,
                    same && strcmp(starts, "(0, 2, 2, 4, 5, 6)") == 0);
        free_matrix(&mat_a);
        free_matrix(&mat_out);
    }

    /* 8. Получение и изменение элемента */
    {
        compress_matrix(DENSE_A, 4, 5, &mat_a);
        double stored = -1.0, missing = -1.0;
        get_element(mat_a, 3, 4, &stored);
        get_element(mat_a, 2, 2, &missing);
        set_element(mat_a, 2, 1, 7.0);      /* вставка в пустую строку */
        set_element(mat_a, 0, 0, 9.0);      /* замена                   */
        set_element(mat_a, 3, 2, 0.0);      /* удаление                 */
        double expected_matrix[20] = {
            9, 0, 0, 2, 0,
            0, 0, 3, 0, 0,
            0, 7, 0, 0, 0,
            1, 0, 0, 0, 6,
        };
        int same = equals_dense(mat_a, expected_matrix, 4, 5);
        snprintf(actual, sizeof actual,
                 "a(3,4) = %g, a(2,2) = %g; после изменений N = %zu, "
                 "матрица %s", stored, missing, mat_a->nonzero_count,
                 same ? "совпадает с ожидаемой" : "не совпадает");
        test_result(8, "get_element, set_element",
                    "Чтение a(3,4) и a(2,2); вставка a(2,1) = 7, замена "
                       "a(0,0) = 9, удаление a(3,2)",
                    "a(3,4) = 6, a(2,2) = 0; после изменений N = 6, матрица "
                    "совпадает с ожидаемой", actual,
                    stored == 6.0 && missing == 0.0 && same &&
                        mat_a->nonzero_count == 6);
        free_matrix(&mat_a);
    }

    /* 9. Подсчёт ненулевых элементов */
    {
        double zeros[2 * 3] = { 0 };
        size_t count_a = 0, count_zero = 0, count_after = 0;
        compress_matrix(DENSE_A, 4, 5, &mat_a);
        compress_matrix(zeros, 2, 3, &mat_b);
        count_nonzero(mat_a, &count_a);
        count_nonzero(mat_b, &count_zero);
        set_element(mat_a, 2, 2, 8.0);
        count_nonzero(mat_a, &count_after);
        snprintf(actual, sizeof actual,
                 "A: N = %zu; нулевая матрица: N = %zu; после вставки "
                 "a(2,2) = 8: N = %zu", count_a, count_zero, count_after);
        test_result(9, "count_nonzero",
                    "Матрица A; нулевая матрица 2 x 3; A после вставки "
                    "элемента",
                    "A: N = 6; нулевая матрица: N = 0; после вставки "
                    "a(2,2) = 8: N = 7", actual,
                    count_a == 6 && count_zero == 0 && count_after == 7);
        free_matrix(&mat_a);
        free_matrix(&mat_b);
    }

    /* 10. Некорректные размеры */
    {
        matrix_status zero_rows = create_matrix(0, 3, 4, &mat_a);
        double one[1] = { 1.0 };
        matrix_status zero_cols = compress_matrix(one, 1, 0, &mat_a);
        compress_matrix(DENSE_A, 4, 5, &mat_b);
        double value = 0.0;
        matrix_status range_status = get_element(mat_b, 4, 0, &value);
        snprintf(actual, sizeof actual, "%s; %s; %s",
                 status_text(zero_rows), status_text(zero_cols),
                 status_text(range_status));
        snprintf(expected, sizeof expected, "%s; %s; %s",
                 status_text(STATUS_ERROR_ARGUMENT),
                 status_text(STATUS_ERROR_ARGUMENT),
                 status_text(STATUS_ERROR_RANGE));
        test_result(10, "create_matrix, compress_matrix, get_element",
                    "Матрица 0 x 3; матрица 1 x 0; элемент (4,0) у A 4 x 5",
                    expected, actual,
                    zero_rows == STATUS_ERROR_ARGUMENT &&
                        zero_cols == STATUS_ERROR_ARGUMENT &&
                        range_status == STATUS_ERROR_RANGE && mat_a == NULL);
        free_matrix(&mat_b);
    }

    /* 11. Несовместимые матрицы */
    {
        compress_matrix(DENSE_A, 4, 5, &mat_a);
        double square[5 * 5] = { 1 };
        compress_matrix(square, 5, 5, &mat_b);
        matrix_status add_status  = add_matrices(mat_a, mat_b, &mat_out);
        matrix_status mult_status = multiply_matrices(mat_a, mat_a, &mat_out);
        matrix_status none_status = add_matrices(NULL, mat_b, &mat_out);
        snprintf(actual, sizeof actual, "%s; %s; %s",
                 status_text(add_status), status_text(mult_status),
                 status_text(none_status));
        snprintf(expected, sizeof expected, "%s; %s; %s",
                 status_text(STATUS_ERROR_SIZE),
                 status_text(STATUS_ERROR_SIZE),
                 status_text(STATUS_ERROR_NO_DATA));
        test_result(11, "add_matrices, multiply_matrices",
                    "A(4x5) + B(5x5); A(4x5) * A(4x5); сложение без "
                    "первой матрицы", expected, actual,
                    add_status == STATUS_ERROR_SIZE &&
                        mult_status == STATUS_ERROR_SIZE &&
                        none_status == STATUS_ERROR_NO_DATA &&
                        mat_out == NULL);
        free_matrix(&mat_a);
        free_matrix(&mat_b);
    }

    /* 12. Заглушки обращения и ранга */
    {
        compress_matrix(DENSE_A, 4, 5, &mat_a);
        size_t rank = 12345;
        matrix_status inverse_status = inverse_matrix(mat_a, &mat_out);
        matrix_status rank_status    = matrix_rank(mat_a, &rank);
        int unchanged = equals_dense(mat_a, DENSE_A, 4, 5);
        snprintf(actual, sizeof actual,
                 "обращение: %s; ранг: %s; результат не создан: %s; "
                 "исходная матрица %s",
                 status_text(inverse_status), status_text(rank_status),
                 (mat_out == NULL && rank == 12345) ? "да" : "нет",
                 unchanged ? "не изменилась" : "изменилась");
        snprintf(expected, sizeof expected,
                 "обращение: %s; ранг: %s; результат не создан: да; "
                 "исходная матрица не изменилась",
                 status_text(STATUS_NOT_IMPLEMENTED),
                 status_text(STATUS_NOT_IMPLEMENTED));
        test_result(12, "inverse_matrix, matrix_rank",
                    "Вызов заглушек для матрицы A", expected, actual,
                    inverse_status == STATUS_NOT_IMPLEMENTED &&
                        rank_status == STATUS_NOT_IMPLEMENTED &&
                        mat_out == NULL && rank == 12345 && unchanged);
        free_matrix(&mat_a);
    }
    (void)buffer;

    out("Итого: пройдено %d, не пройдено %d\n\n", tests_passed, tests_failed);
}

/* ================================================================== */
/*  ИЗМЕРЕНИЕ ПАМЯТИ                                                   */
/* ================================================================== */

static void memory_row(size_t size, double percent)
{
    sparse_matrix *mat = NULL;
    memory_info info;
    generator_config config = { percent / 100.0, 11u };
    if (generate_matrix(size, size, config, &mat) == STATUS_OK &&
        calculate_memory(mat, &info) == STATUS_OK) {
        out("%7zu x %-7zu %8.2f %12zu %14zu %14zu %10.2f\n", size, size,
            percent, mat->nonzero_count, info.dense_bytes, info.sparse_bytes,
            info.saving_percent);
    } else {
        out("%7zu x %-7zu %8.2f  не удалось создать матрицу\n", size, size,
            percent);
    }
    free_matrix(&mat);
}

static void run_memory(void)
{
    out("==================== ОБЪЁМ ПАМЯТИ ====================\n");
    out("sizeof(double) = %zu, sizeof(size_t) = %zu, "
        "sizeof(sparse_matrix) = %zu байт\n",
        sizeof(double), sizeof(size_t), sizeof(sparse_matrix));
    out("Обычная: m * n * sizeof(double); CSR: N * (sizeof(double) + "
        "sizeof(size_t)) + (m + 1) * sizeof(size_t) + sizeof(sparse_matrix)\n\n");
    out("Таблица М. Объём памяти для разных матриц\n"
        "       Размер    Плотн.%            N   Обычная, байт      CSR, байт  "
        "Экономия%\n");
    struct { size_t size; double percent; } cases[] = {
        { 100, 1 }, { 1000, 0.1 }, { 1000, 1 }, { 1000, 10 }, { 1000, 50 },
        { 1000, 100 }, { 5000, 1 }, { 10000, 0.1 },
    };
    for (size_t step = 0; step < sizeof cases / sizeof *cases; step++) {
        memory_row(cases[step].size, cases[step].percent);
    }
    out("\n");
}

/* ================================================================== */
/*  ИЗМЕРЕНИЕ ВРЕМЕНИ                                                  */
/* ================================================================== */

static double now_seconds(void)
{
#ifdef _WIN32
    LARGE_INTEGER frequency, counter;
    QueryPerformanceFrequency(&frequency);
    QueryPerformanceCounter(&counter);
    return (double)counter.QuadPart / (double)frequency.QuadPart;
#else
    struct timespec moment;
    timespec_get(&moment, TIME_UTC);
    return (double)moment.tv_sec + (double)moment.tv_nsec * 1e-9;
#endif
}

static void dense_add(const double *a, const double *b, double *c,
                      size_t total)
{
    for (size_t index = 0; index < total; index++) {
        c[index] = a[index] + b[index];
    }
}

static void dense_transpose(const double *a, double *c, size_t size)
{
    for (size_t row = 0; row < size; row++) {
        for (size_t col = 0; col < size; col++) {
            c[col * size + row] = a[row * size + col];
        }
    }
}

static void dense_multiply(const double *a, const double *b, double *c,
                           size_t size)
{
    for (size_t row = 0; row < size; row++) {
        for (size_t col = 0; col < size; col++) {
            c[row * size + col] = 0.0;
        }
        for (size_t inner = 0; inner < size; inner++) {
            double value_a = a[row * size + inner];
            for (size_t col = 0; col < size; col++) {
                c[row * size + col] += value_a * b[inner * size + col];
            }
        }
    }
}

static void run_time(void)
{
    enum { SIZE = 500, READS = 1000000, REPEAT_FAST = 20, REPEAT_SLOW = 3 };
    out("==================== ВРЕМЯ ВЫПОЛНЕНИЯ ====================\n");
    out("Матрицы %d x %d. Чтение элемента: %d случайных обращений, время на "
        "одно обращение в нс.\nСложение и транспонирование: среднее из %d "
        "повторений, умножение: среднее из %d повторений, время в мс.\n\n",
        SIZE, SIZE, READS, REPEAT_FAST, REPEAT_SLOW);
    out("Плотн.%%        N  Операция            Обычная     CSR\n");

    double percents[] = { 1, 10, 50 };
    double *result = malloc((size_t)SIZE * SIZE * sizeof(double));
    size_t *rows   = malloc(READS * sizeof(size_t));
    size_t *cols   = malloc(READS * sizeof(size_t));
    if (result == NULL || rows == NULL || cols == NULL) {
        out("Не хватило памяти для замеров.\n");
        free(result);
        free(rows);
        free(cols);
        return;
    }
    unsigned state = 1u;
    for (size_t index = 0; index < READS; index++) {
        state = state * 1103515245u + 12345u;
        rows[index] = (state >> 8) % SIZE;
        state = state * 1103515245u + 12345u;
        cols[index] = (state >> 8) % SIZE;
    }

    for (size_t step = 0; step < sizeof percents / sizeof *percents; step++) {
        sparse_matrix *mat_a = NULL, *mat_b = NULL, *mat_out = NULL;
        double *dense_a = NULL, *dense_b = NULL;
        generator_config config_a = { percents[step] / 100.0, 21u };
        generator_config config_b = { percents[step] / 100.0, 22u };
        generate_matrix(SIZE, SIZE, config_a, &mat_a);
        generate_matrix(SIZE, SIZE, config_b, &mat_b);
        memory_info info;
        calculate_memory(mat_a, &info);
        out("Память матрицы A при плотности %.0f %%: обычная %zu байт, "
            "CSR %zu байт, экономия %.2f %%\n", percents[step],
            info.dense_bytes, info.sparse_bytes, info.saving_percent);
        decompress_matrix(mat_a, &dense_a);
        decompress_matrix(mat_b, &dense_b);
        double start, dense_time, sparse_time;
        volatile double sink = 0.0;

        start = now_seconds();
        for (size_t index = 0; index < READS; index++) {
            sink += dense_a[rows[index] * SIZE + cols[index]];
        }
        dense_time = now_seconds() - start;
        start = now_seconds();
        for (size_t index = 0; index < READS; index++) {
            double value;
            get_element(mat_a, rows[index], cols[index], &value);
            sink += value;
        }
        sparse_time = now_seconds() - start;
        out("%6.0f %8zu  Чтение элемента, нс %8.1f %8.1f\n", percents[step],
            mat_a->nonzero_count, dense_time / READS * 1e9,
            sparse_time / READS * 1e9);

        start = now_seconds();
        for (int repeat = 0; repeat < REPEAT_FAST; repeat++) {
            dense_add(dense_a, dense_b, result, (size_t)SIZE * SIZE);
        }
        dense_time = (now_seconds() - start) / REPEAT_FAST;
        start = now_seconds();
        for (int repeat = 0; repeat < REPEAT_FAST; repeat++) {
            add_matrices(mat_a, mat_b, &mat_out);
            free_matrix(&mat_out);
        }
        sparse_time = (now_seconds() - start) / REPEAT_FAST;
        out("%6.0f %8zu  Сложение, мс        %8.3f %8.3f\n", percents[step],
            mat_a->nonzero_count, dense_time * 1e3, sparse_time * 1e3);

        start = now_seconds();
        for (int repeat = 0; repeat < REPEAT_FAST; repeat++) {
            dense_transpose(dense_a, result, SIZE);
        }
        dense_time = (now_seconds() - start) / REPEAT_FAST;
        start = now_seconds();
        for (int repeat = 0; repeat < REPEAT_FAST; repeat++) {
            transpose_matrix(mat_a, &mat_out);
            free_matrix(&mat_out);
        }
        sparse_time = (now_seconds() - start) / REPEAT_FAST;
        out("%6.0f %8zu  Транспонирование, мс%8.3f %8.3f\n", percents[step],
            mat_a->nonzero_count, dense_time * 1e3, sparse_time * 1e3);

        start = now_seconds();
        for (int repeat = 0; repeat < REPEAT_SLOW; repeat++) {
            dense_multiply(dense_a, dense_b, result, SIZE);
        }
        dense_time = (now_seconds() - start) / REPEAT_SLOW;
        start = now_seconds();
        for (int repeat = 0; repeat < REPEAT_SLOW; repeat++) {
            multiply_matrices(mat_a, mat_b, &mat_out);
            free_matrix(&mat_out);
        }
        sparse_time = (now_seconds() - start) / REPEAT_SLOW;
        out("%6.0f %8zu  Умножение, мс       %8.3f %8.3f\n", percents[step],
            mat_a->nonzero_count, dense_time * 1e3, sparse_time * 1e3);

        (void)sink;
        free(dense_a);
        free(dense_b);
        free_matrix(&mat_a);
        free_matrix(&mat_b);
    }
    free(result);
    free(rows);
    free(cols);
    out("\n");
}

int main(void)
{
#ifdef _WIN32
    SetConsoleOutputCP(CP_UTF8);
#endif
    report_file = fopen("results.txt", "w");

    out("Отчёт программы SparseMatrixTests\n");
#if defined(_MSC_VER)
    out("Компилятор: Microsoft Visual C++, _MSC_VER = %d\n", _MSC_VER);
#elif defined(__clang__)
    out("Компилятор: Clang %d.%d\n", __clang_major__, __clang_minor__);
#elif defined(__GNUC__)
    out("Компилятор: GCC %d.%d\n", __GNUC__, __GNUC_MINOR__);
#endif
    out("Разрядность: %zu бит, сборка: %s\n\n", sizeof(void *) * 8,
#ifdef NDEBUG
        "Release"
#else
        "Debug"
#endif
    );

    run_tests();
    run_memory();
    run_time();

    if (report_file != NULL) {
        fclose(report_file);
        printf("Результаты сохранены в файл results.txt\n");
    }
    return tests_failed == 0 ? 0 : 1;
}
