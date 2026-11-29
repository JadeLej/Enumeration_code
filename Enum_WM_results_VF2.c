#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdbool.h>
#include <string.h>
#include <time.h>
#include <errno.h>
#include <igraph.h>
#include <assert.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <sys/time.h>
#include <omp.h>
#include <dirent.h>
#include <sys/resource.h>

typedef struct {
    int num_matrices;
    int rows, cols;
    int ***data;
} MatrixCollection;

MatrixCollection* MatrixCollection_init(int num_matrices, int rows, int cols) {
    MatrixCollection *mc = malloc(sizeof(MatrixCollection));
    assert(mc != NULL);

    mc->num_matrices = num_matrices;
    mc->rows = rows;
    mc->cols = cols;

    mc->data = malloc(num_matrices * sizeof(int**));
    assert(mc->data != NULL);

    for (int m = 0; m < num_matrices; m++) {
        mc->data[m] = malloc(rows * sizeof(int*));
        assert(mc->data[m] != NULL);

        for (int i = 0; i < rows; i++) {
            mc->data[m][i] = malloc(cols * sizeof(int));
            assert(mc->data[m][i] != NULL);

            for (int j = 0; j < cols; j++) {
                mc->data[m][i][j] = 0;
            }
        }
    }

    return mc;
}

void MatrixCollection_free(MatrixCollection *mc) {
    if (mc == NULL) return;

    for (int m = 0; m < mc->num_matrices; m++) {
        if (mc->data[m] != NULL) {
            for (int i = 0; i < mc->rows; i++) {
                free(mc->data[m][i]);
            }
            free(mc->data[m]);
        }
    }
    free(mc->data);
    free(mc);
}

void MatrixCollection_print(MatrixCollection *mc) {
    if (mc == NULL) {
        printf("MatrixCollection is NULL\n");
        return;
    }
    if (mc->num_matrices == 0){
        printf("There is no matrices in this collection\n");
        return;
    }
    printf("MatrixCollection (%d matrices, %dx%d each):\n",
           mc->num_matrices, mc->rows, mc->cols);

    for (int m = 0; m < mc->num_matrices; m++) {
        printf("\nMatrix %d:\n", m);
        for (int i = 0; i < mc->rows; i++) {
            for (int j = 0; j < mc->cols; j++) {
                printf("%d ", mc->data[m][i][j]);
            }
            printf("\n");
        }
    }
}

MatrixCollection* MatrixCollection_from_single(int **mat, int rows, int cols) {
    if (mat == NULL) return NULL;

    MatrixCollection *mc = MatrixCollection_init(1, rows, cols);

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            mc->data[0][i][j] = mat[i][j];
        }
    }

    return mc;
}

void MatrixCollection_append(MatrixCollection *mc, int **matrix) {
    mc->data = realloc(mc->data, (mc->num_matrices + 1) * sizeof(int **));
    mc->data[mc->num_matrices] = matrix;
    mc->num_matrices += 1;
}

void save_file_with_m_k(const char* base_folder, int m, int k, int z, int i, int** matrix, int rows, int cols) {
    char folder_path[512];
    char output_path[1024];
    char filename[20];

    char folder_name[256];
    snprintf(folder_name, sizeof(folder_name), "W_D_rows(%d)_weight(%d)_columns(%d)", m, k, z);

    if (strlen(base_folder) == 0) {
        snprintf(folder_path, sizeof(folder_path), "%s", folder_name);
    } else {
        size_t len = strlen(base_folder);
        if (base_folder[len - 1] == '/' || base_folder[len - 1] == '\\') {
            snprintf(folder_path, sizeof(folder_path), "%s%s", base_folder, folder_name);
        } else {
            snprintf(folder_path, sizeof(folder_path), "%s/%s", base_folder, folder_name);
        }
    }

    #ifdef _WIN32
        _mkdir(folder_path);
    #else
        mkdir(folder_path, 0777);
    #endif

    snprintf(filename, sizeof(filename), "%d.txt", i);
    snprintf(output_path, sizeof(output_path), "%s/%s", folder_path, filename);

    FILE *file = fopen(output_path, "w");
    if (file == NULL) {
        printf("Error opening or creating the file at %s!\n", output_path);
        return;
    }

    for (int row = 0; row < rows; row++) {
        for (int col = 0; col < cols; col++) {
            fprintf(file, "%d ", matrix[row][col]);
        }
        fprintf(file, "\n");
    }

    fclose(file);
    printf("Matrix saved to file successfully at %s.\n", output_path);
}

void save_file_with_m_k2(const char* base_folder, int m, int k, int z, int i, int** matrix, int rows, int cols) {
    char folder_path[512];
    char output_path[1024];
    char filename[20];

    char folder_name[256];
    snprintf(folder_name, sizeof(folder_name), "W_D_rows(%d)_weight(%d)_columns(%d)_partial", m, k, z);

    if (strlen(base_folder) == 0) {
        snprintf(folder_path, sizeof(folder_path), "%s", folder_name);
    } else {
        size_t len = strlen(base_folder);
        if (base_folder[len - 1] == '/' || base_folder[len - 1] == '\\') {
            snprintf(folder_path, sizeof(folder_path), "%s%s", base_folder, folder_name);
        } else {
            snprintf(folder_path, sizeof(folder_path), "%s/%s", base_folder, folder_name);
        }
    }

    #ifdef _WIN32
        _mkdir(folder_path);
    #else
        mkdir(folder_path, 0777);
    #endif

    snprintf(filename, sizeof(filename), "%d.txt", i);
    snprintf(output_path, sizeof(output_path), "%s/%s", folder_path, filename);

    FILE *file = fopen(output_path, "w");
    if (file == NULL) {
        printf("Error opening or creating the file at %s!\n", output_path);
        return;
    }

    for (int row = 0; row < rows; row++) {
        for (int col = 0; col < cols; col++) {
            fprintf(file, "%d ", matrix[row][col]);
        }
        fprintf(file, "\n");
    }

    fclose(file);
    printf("Matrix saved to file successfully at %s.\n", output_path);
}

void MatrixCollection_savefile(const char* base_folder, int m, int k, int z, const MatrixCollection* collection) {
    if (!collection || collection->num_matrices == 0) {
        printf("Nothing to save. Collection is empty.\n");
        return;
    }

    for (int i = 0; i < collection->num_matrices; i++) {
        save_file_with_m_k(base_folder, m, k, z, i, collection->data[i], collection->rows, collection->cols);
    }
}

void MatrixCollection_savefile2(const char* base_folder, int m, int k, int z, const MatrixCollection* collection, double iter) {
    if (!collection || collection->num_matrices == 0) {
        printf("Nothing to save. Collection is empty.\n");
        return;
    }
    if(iter == 1.0){
        for (int i = 0; i < collection->num_matrices; i++) {
            save_file_with_m_k(base_folder, m, k, z, i, collection->data[i], collection->rows, collection->cols);
        }
    }
    else {
        for (int i = 0; i < collection->num_matrices; i++) {
            save_file_with_m_k2(base_folder, m, k, z, i, collection->data[i], collection->rows, collection->cols);
        }
    }
}

int** alloc_matrix(int rows, int cols) {
    int** m = malloc(rows * sizeof(*m));
    if (!m) return NULL;
    for (int i = 0; i < rows; ++i) {
        m[i] = calloc(cols, sizeof(**m));
        if (!m[i]) {
            while (--i >= 0) free(m[i]);
            free(m);
            return NULL;
        }
    }
    return m;
}

void free_matrix(int** matrix, int rows) {
    if (!matrix) return;

    for (int i = 0; i < rows; i++) {
        free(matrix[i]);
    }
    free(matrix);
}

void print_matrix(int** matrix, int rows, int cols) {
    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            printf("%d ", matrix[i][j]);
        }
        printf("\n");
    }
}

void print_matrix_double(double** matrix, int rows, int cols) {
    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            printf("%lf ", matrix[i][j]);
        }
        printf("\n");
    }
}

void print_vector(int* vector, int m) {
    for (int i = 0; i < m; i++) {
        printf("%d ", vector[i]);
    }
    printf("\n");
}

int* extract_column(int** matrix, int rows, int col) {
    int* result = (int*)malloc(rows * sizeof(int));
    if (result == NULL) {
        printf("Memory allocation failed!\n");
        exit(1);
    }
    for (int i = 0; i < rows; i++) {
        result[i] = matrix[i][col];
    }

    return result;
}

int** extract_columns(int** matrix, int rows, int start_col, int end_col) {
    int cols_out = end_col - start_col + 1;

    int** result = (int**)malloc(rows * sizeof(int*));
    if (result == NULL) {
        printf("Memory allocation failed!\n");
        exit(1);
    }

    for (int i = 0; i < rows; i++) {
        result[i] = (int*)malloc(cols_out * sizeof(int));
        if (result[i] == NULL) {
            printf("Memory allocation failed!\n");
            exit(1);
        }
        for (int j = 0; j < cols_out; j++) {
            result[i][j] = matrix[i][start_col + j];
        }
    }

    return result;
}

bool is_matrix_orthogonal(int** W, int m, int k, int z) {
    for (int i = 0; i < z; i++) {
        int norm = 0;
        for (int row = 0; row < m; row++) {
            norm += W[row][i] * W[row][i];
        }
        if (norm != k)
            return false;
        for (int j = i + 1; j < z; j++) {
            int dot = 0;
            for (int row = 0; row < m; row++) {
                dot += W[row][i] * W[row][j];
            }
            if (dot != 0)
                return false;
        }
    }
    return true;
}

int generate_kzero_vectors_even_tail(int m, int k, int*** result) {
    int max_vectors = 1 << m;
    int** vectors = malloc(max_vectors * sizeof(int*));
    int count = 0;

    for (int mask = max_vectors - 1; mask >= 0; mask--) {
        if (__builtin_popcount(mask) != m - k) continue;

        int* vec = malloc(m * sizeof(int));
        for (int i = 0; i < m; i++) {
            vec[i] = (mask & (1 << i)) ? 1 : 0;
        }

        int zero_in_tail = 0;
        for (int i = k; i < m; i++) {
            if (vec[i] == 0) zero_in_tail++;
        }

        if (zero_in_tail % 2 == 0) {
            vectors[count++] = vec;
        } else {
            free(vec);
        }
    }

    *result = vectors;

    return count;
}

int filtered_vectors_cond(int m, int k, int* v, int*** result) {
    int** all_vectors;
    int total = generate_kzero_vectors_even_tail(m, m - k, &all_vectors);
    int** out = (int**)malloc(total * sizeof(int*));
    int count = 0;

    for (int i = 0; i < total; i++) {
        bool valid = true;
        for (int j = 0; j < m; j++) {
            if (v[j] == m - k && all_vectors[i][j] == 0) {
                valid = false;
                break;
            }
        }
        if (valid) {
            out[count] = (int*)malloc(m * sizeof(int));
            for (int k = 0; k < m; k++) {
                out[count][k] = all_vectors[i][k];
            }
            count++;
        }
    }
    for (int i = 0; i < total; i++) {
        free(all_vectors[i]);
    }
    free(all_vectors);
    *result = out;

    return count;
}

void count_zeros_per_row(int** matrix, int rows, int cols, int* out_counts) {
    for (int i = 0; i < rows; i++) {
        int count = 0;
        for (int j = 0; j < cols; j++) {
            if (matrix[i][j] == 0) {
                count++;
            }
        }
        out_counts[i] = count;
    }
}

int** append_column(int** matrix, int rows, int cols, int* column) {
    int** new_matrix = (int**)malloc(rows * sizeof(int*));
    for (int i = 0; i < rows; i++) {
        new_matrix[i] = (int*)malloc((cols + 1) * sizeof(int));
        for (int j = 0; j < cols; j++) {
            new_matrix[i][j] = matrix[i][j];
        }
        new_matrix[i][cols] = column[i];
    }
    return new_matrix;
}

bool zero_positions_match(int** A, int** B, int rows, int cols) {
    for (int r = 0; r < rows; r++)
        for (int c = 0; c < cols; c++)
            if ((A[r][c] == 0) != (B[r][c] == 0))
                return false;
    return true;
}

int* replace_ones_with_vector(int* binary_column, int* second_column, int n, int k) {
    int* result = malloc(n * sizeof(int));
    if (!result) return NULL;
    for (int i = 0; i < n; i++) {
        if (i < k) {
            result[i] = binary_column[i];
        } else {
            result[i] = (binary_column[i] == 1) ? second_column[i - k] : 0;
        }
    }

    return result;
}

int generate_vectors_from_binary_and_second_column(const int* binary_column, const int* second_column, int m, int k, int*** out_vectors) {
    int head_len = m - k;
    int tail_len = k;

    int variable_head_pos[head_len];
    int var_count = 0;
    for (int i = 1; i < head_len; i++) {
        if (binary_column[i] == 1) {
            variable_head_pos[var_count++] = i;
        }
    }

    int sec_col_count = 0;
    for (int i = m - k; i < m; i++) {
        if (binary_column[i] == 1) {
            sec_col_count++;
        }
    }

    int total = 1 << var_count;
    int** vectors = malloc(total * sizeof(int*));
    if (!vectors) return -1;

    for (int comb = 0; comb < total; comb++) {
        int* vec = malloc(m * sizeof(int));
        if (!vec) return -1;

        vec[0] = binary_column[0];

        for (int i = 1; i < head_len; i++) {
            if (binary_column[i] == 0) {
                vec[i] = 0;
            } else {
                int idx = -1;
                for (int j = 0; j < var_count; j++) {
                    if (variable_head_pos[j] == i) {
                        idx = j;
                        break;
                    }
                }
                vec[i] = (comb & (1 << idx)) ? 1 : -1;
            }
        }
        int sc_idx = 0;
        for (int i = m - k; i < m; i++) {
            if (binary_column[i] == 1) {
                vec[i] = second_column[sc_idx++];
            } else {
                vec[i] = 0;
            }
        }

        vectors[comb] = vec;
    }

    *out_vectors = vectors;
    return total;
}

int build_weight(igraph_t *graph, igraph_vector_int_t *colors, int **matrix, size_t N, size_t m){
    igraph_vector_int_t edges;
    igraph_vector_int_init(&edges, 0);
    igraph_vector_int_resize(colors, 2 * N + 2 * m);
    size_t total_vertices = 2 * N + 2 * m;
    for (size_t i = 0; i < N; ++i) {
        VECTOR(*colors)[i] = 0;
    }
    for (size_t i = N; i < 2 * N; ++i) {
        VECTOR(*colors)[i] = 1;
    }
    for (size_t j = 0; j < 2 * m; ++j) {
        VECTOR(*colors)[2 * N + j] = 2;
    }
    for (size_t i = 0; i < N; ++i) {
        igraph_vector_int_push_back(&edges, i);
        igraph_vector_int_push_back(&edges, N + i);
    }
    for (size_t j = 0; j < m; ++j) {
        igraph_vector_int_push_back(&edges, 2 * N + j);
        igraph_vector_int_push_back(&edges, 2 * N + m + j);
    }
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < m; ++j) {
            int entry = matrix[i][j];
            if (entry == 1) {
                igraph_vector_int_push_back(&edges, i);
                igraph_vector_int_push_back(&edges, 2 * N + j);
                igraph_vector_int_push_back(&edges, N + i);
                igraph_vector_int_push_back(&edges, 2 * N + m + j);
            } else if (entry == -1) {
                igraph_vector_int_push_back(&edges, i);
                igraph_vector_int_push_back(&edges, 2 * N + m + j);
                igraph_vector_int_push_back(&edges, N + i);
                igraph_vector_int_push_back(&edges, 2 * N + j);
        }
        }
    }
    igraph_create(graph, &edges, total_vertices, IGRAPH_UNDIRECTED);
    igraph_vector_int_destroy(&edges);
    return 0;
}

igraph_bool_t is_isomorphic(int** M1, int** M2, int N, int n){
    igraph_bool_t iso;
    igraph_t g1, g2;
    igraph_vector_int_t colors1, colors2;
    igraph_vector_int_t map12, map21;
    igraph_vector_int_init(&colors1, 0);
    igraph_vector_int_init(&colors2, 0);
    igraph_vector_int_init(&map12, 0);
    igraph_vector_int_init(&map21, 0);
    build_weight(&g1, &colors1, M1, N, n);
    build_weight(&g2, &colors2, M2, N, n);

    igraph_isomorphic_bliss(&g1, &g2, &colors1, &colors2, &iso, &map12, &map21, IGRAPH_BLISS_F, NULL, NULL);

    igraph_destroy(&g1);
    igraph_destroy(&g2);
    igraph_vector_int_destroy(&colors1);
    igraph_vector_int_destroy(&colors2);
    igraph_vector_int_destroy(&map12);
    igraph_vector_int_destroy(&map21);
    return iso;
}

void filter_non_isomorphic_and_orthogonal(int** new_matrix, MatrixCollection* collection, int N, int k, int n, igraph_bool_t add_if_non_iso) {

    if(is_matrix_orthogonal(new_matrix, N, k, n)){

        if (collection == NULL) {
            add_if_non_iso = false;
            collection = MatrixCollection_init(1, N, n);
            for (int i = 0; i < N; i++) {
                for (int j = 0; j < n; j++) {
                    collection->data[0][i][j] = new_matrix[i][j];
                }
            }
        }
        else {
            igraph_bool_t is_iso = false;

            for (int i = 0; i < collection->num_matrices; i++) {
                if (is_isomorphic(new_matrix, collection->data[i], N, n)) {
                    is_iso = true;
                    add_if_non_iso = true;
                    break;
                }
            }

            if (!is_iso) {
                add_if_non_iso = false;
                int*** new_data = realloc(collection->data, (collection->num_matrices + 1) * sizeof(int**));
                collection->data = new_data;

                collection->data[collection->num_matrices] = alloc_matrix(N, n);

                for (int i = 0; i < N; i++) {
                    for (int j = 0; j < n; j++) {
                        collection->data[collection->num_matrices][i][j] = new_matrix[i][j];
                    }
                }
                collection->num_matrices++;
            }
        }
    }
}

int build_weight2(igraph_t *graph, igraph_vector_int_t *colors, int **matrix, size_t N, size_t m){
    igraph_vector_int_t edges;
    igraph_vector_int_init(&edges, 0);
    igraph_vector_int_resize(colors, 2 * N + 2 * m);
    size_t total_vertices = 2 * N + 2 * m;
    for (size_t i = 0; i < 2 * N; ++i) {
        VECTOR(*colors)[i] = 0;
    }
    for (size_t j = 0; j < 2 * m; ++j) {
        VECTOR(*colors)[2 * N + j] = 1;
    }
    for (size_t i = 0; i < N; ++i) {
        igraph_vector_int_push_back(&edges, i);
        igraph_vector_int_push_back(&edges, N + i);
    }
    for (size_t j = 0; j < m; ++j) {
        igraph_vector_int_push_back(&edges, 2 * N + j);
        igraph_vector_int_push_back(&edges, 2 * N + m + j);
    }
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < m; ++j) {
            int entry = matrix[i][j];
            if (entry == 1) {
                igraph_vector_int_push_back(&edges, i);
                igraph_vector_int_push_back(&edges, 2 * N + j);
                igraph_vector_int_push_back(&edges, N + i);
                igraph_vector_int_push_back(&edges, 2 * N + m + j);
            } else if (entry == -1) {
                igraph_vector_int_push_back(&edges, i);
                igraph_vector_int_push_back(&edges, 2 * N + m + j);
                igraph_vector_int_push_back(&edges, N + i);
                igraph_vector_int_push_back(&edges, 2 * N + j);
        }
        }
    }
    igraph_create(graph, &edges, total_vertices, IGRAPH_UNDIRECTED);
    igraph_vector_int_destroy(&edges);
    return 0;
}

igraph_bool_t is_isomorphic2(int** M1, int** M2, int N, int n){
    igraph_bool_t iso;
    igraph_t g1, g2;
    igraph_vector_int_t colors1, colors2;
    igraph_vector_int_t map12, map21;
    igraph_vector_int_init(&colors1, 0);
    igraph_vector_int_init(&colors2, 0);
    igraph_vector_int_init(&map12, 0);
    igraph_vector_int_init(&map21, 0);
    build_weight2(&g1, &colors1, M1, N, n);
    build_weight2(&g2, &colors2, M2, N, n);

    igraph_isomorphic_bliss(&g1, &g2, &colors1, &colors2, &iso, &map12, &map21, IGRAPH_BLISS_F, NULL, NULL);

    igraph_destroy(&g1);
    igraph_destroy(&g2);
    igraph_vector_int_destroy(&colors1);
    igraph_vector_int_destroy(&colors2);
    igraph_vector_int_destroy(&map12);
    igraph_vector_int_destroy(&map21);
    return iso;
}

void filter_non_isomorphic_and_orthogonal2(int** new_matrix, MatrixCollection* collection, int N, int k, int n, igraph_bool_t add_if_non_iso) {

    if(is_matrix_orthogonal(new_matrix, N, k, n)){

        if (collection == NULL) {
            add_if_non_iso = false;
            collection = MatrixCollection_init(1, N, n);
            for (int i = 0; i < N; i++) {
                for (int j = 0; j < n; j++) {
                    collection->data[0][i][j] = new_matrix[i][j];
                }
            }
        }
        else {
            igraph_bool_t is_iso = false;

            for (int i = 0; i < collection->num_matrices; i++) {
                if (is_isomorphic2(new_matrix, collection->data[i], N, n)) {
                    is_iso = true;
                    add_if_non_iso = true;
                    break;
                }
            }

            if (!is_iso) {
                add_if_non_iso = false;
                int*** new_data = realloc(collection->data, (collection->num_matrices + 1) * sizeof(int**));
                collection->data = new_data;

                collection->data[collection->num_matrices] = alloc_matrix(N, n);

                for (int i = 0; i < N; i++) {
                    for (int j = 0; j < n; j++) {
                        collection->data[collection->num_matrices][i][j] = new_matrix[i][j];
                    }
                }
                collection->num_matrices++;
            }
        }
    }
}

MatrixCollection* create_first_column(int m, int k) {
    MatrixCollection* output = MatrixCollection_init(1, m, 1);
    if (!output) return NULL;

    for (int i = 0; i < m; i++) {
        if (i < k) {
            output->data[0][i][0] = 0;
        } else {
            output->data[0][i][0] = 1;
        }
    }

    return output;
}

bool matrices_equal(int** mat1, int** mat2, int rows, int cols) {
    for (int r = 0; r < rows; ++r) {
        for (int c = 0; c < cols; ++c) {
            if ((mat1[r][c] - mat2[r][c]) != 0) {
                return false;
            }
        }
    }
    return true;
}

int count_zeros_in_prefix(int* vec, int k) {
    int count = 0;
    for (int i = 0; i < k; i++) {
        if (vec[i] == 0) {
            count++;
        }
    }
    return count;
}

MatrixCollection* gen_cols_vf(int m, int k, int z, MatrixCollection* prev) {
    MatrixCollection* result = (MatrixCollection*)malloc(sizeof(MatrixCollection));
    result->num_matrices = 0;
    result->rows = m;
    result->cols = z + 1;
    result->data = NULL;

    int capacity = 64;
    result->data = (int***)malloc(capacity * sizeof(int**));
    assert(result->data != NULL);
    for(int i = 0; i < prev->num_matrices; i++){
        int** matrix = prev->data[i];
        int* row_zero_counts = (int*)malloc(m * sizeof(int));
        count_zeros_per_row(matrix, m, z, row_zero_counts);

        int** candidates;
        int num_candidates = filtered_vectors_cond(m, k, row_zero_counts, &candidates);

        for (int j = 0; j < num_candidates; j++) {
            if (result->num_matrices >= capacity) {
                capacity *= 2;
                int*** new_data = (int***)realloc(result->data, capacity * sizeof(int**));
                assert(new_data != NULL);
                result->data = new_data;
            }

            int** extended = append_column(matrix, m, z, candidates[j]);

            result->data[result->num_matrices++] = extended;
        }

        for (int j = 0; j < num_candidates; j++) free(candidates[j]);
        free(candidates);
        free(row_zero_counts);
    }
    if (result->num_matrices < capacity) {
        int*** new_data = (int***)realloc(result->data, result->num_matrices * sizeof(int**));
        if (new_data != NULL || result->num_matrices == 0) {
            result->data = new_data;
        }
    }

    return result;
}

int** generate_balanced_columns(int k, int* out_count) {
    int half = k / 2;
    int positions = k;
    int total_masks = 1 << positions;

    int capacity = 64;
    int count = 0;

    int** out = malloc(k * sizeof(int*));
    for (int i = 0; i < k; i++) {
        out[i] = malloc(capacity * sizeof(int));
    }

    for (int mask = 0; mask < total_masks; mask++) {
        if (__builtin_popcount(mask) != half)
            continue;

        if (count >= capacity) {
            capacity *= 2;
            for (int i = 0; i < k; i++) {
                out[i] = realloc(out[i], capacity * sizeof(int));
            }
        }

        for (int i = 0; i < k; i++) {
            out[i][count] = (mask & (1 << i)) ? +1 : -1;
        }

        count++;
    }

    *out_count = count;
    return out;
}

int** fold_over(int** mat, int rows, int cols){
    int** result = (int**)malloc((2 * rows) * sizeof(int*));
    if (result == NULL) return NULL;

    for (int i = 0; i < 2 * rows; i++) {
        result[i] = (int*)malloc(cols * sizeof(int));
        if (result[i] == NULL) {
            for (int j = 0; j < i; j++) free(result[j]);
            free(result);
            return NULL;
        }
    }

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            result[i][j] = mat[i][j];
        }
    }

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            result[rows + i][j] = -mat[i][j];
        }
    }

    return result;
}

int** build_model_matrix(int** mat, int m, int z, int zeros){
    int ncols = z + z + (z * (z - 1)) / 2;
    int** in_mat = fold_over(mat, m, z);
    int** out_mat = alloc_matrix(2 * m, ncols);
    for (int i = 0; i < 2 * m; i++) {
        int col = 0;

        for (int j = 0; j < z; j++) {
            out_mat[i][col++] = in_mat[i][j];
        }
        for (int j = 0; j < z; j++) {
            for (int k = j + 1; k < z; k++) {
                out_mat[i][col++] = in_mat[i][j] * in_mat[i][k];
            }
        }

        for (int j = 0; j < z; j++) {
            out_mat[i][col++] = in_mat[i][j] * in_mat[i][j];
        }
    }
    return out_mat;
}

double mean_column(int **X, int n_rows, int col_index) {
    double sum = 0.0;
    for (int i = 0; i < n_rows; i++)
        sum += (double)X[i][col_index];
    return sum / n_rows;
}

double std_column(int **X, int n_rows, int col_index, double mean) {
    double sum = 0.0;
    for (int i = 0; i < n_rows; i++) {
        double val = (double)X[i][col_index];
        sum += (val - mean) * (val - mean);
    }
    return sqrt(sum / (n_rows - 1));
}

double corr_columns(int **X, int n_rows, int col1, int col2) {
    double mean1 = 0.0, mean2 = 0.0;
    for (int i = 0; i < n_rows; i++) {
        mean1 += (double) X[i][col1];
        mean2 += (double) X[i][col2];
    }
    mean1 /= (double) n_rows;
    mean2 /= (double) n_rows;

    double num = 0.0, den1 = 0.0, den2 = 0.0;
    for (int i = 0; i < n_rows; i++) {
        double v1 = (double) X[i][col1] - mean1;
        double v2 = (double) X[i][col2] - mean2;
        num  += v1 * v2;
        den1 += v1 * v1;
        den2 += v2 * v2;
    }
    if (den1 == 0 || den2 == 0) return 0.0;
    return num / sqrt(den1 * den2);
}

double correlation_metric(int **model_mat, int n_rows, int z, const char *mode, const char *metric) {
    int main_end = z;
    int inter_start = main_end;
    int inter_count = (z * (z - 1)) / 2;
    int inter_end = inter_start + inter_count;
    int quad_start = inter_end;
    int quad_end = quad_start + z;

    double sum_abs = 0.0;
    double sum_sq  = 0.0;
    int count = 0;

    if (strcmp(mode, "II") == 0) {

        for (int i = inter_start; i < inter_end; i++) {
            for (int j = i + 1; j < inter_end; j++) {
                double r = corr_columns(model_mat, n_rows, i, j);
                sum_abs += fabs(r);
                sum_sq  += r * r;
                count++;
            }
        }
    } else if (strcmp(mode, "QI") == 0) {

        for (int i = quad_start; i < quad_end; i++) {
            for (int j = inter_start; j < inter_end; j++) {
                double r = corr_columns(model_mat, n_rows, i, j);
                sum_abs += fabs(r);
                sum_sq  += r * r;
                count++;
            }
        }
    } else if (strcmp(mode, "QQ") == 0) {

        for (int i = quad_start; i < quad_end; i++) {
            for (int j = i + 1; j < quad_end; j++) {
                double r = corr_columns(model_mat, n_rows, i, j);
                sum_abs += fabs(r);
                sum_sq  += r * r;
                count++;
            }
        }
    } else {
        printf("Unknown mode: %s (use II, QI, QQ)\n", mode);
        return 0.0;
    }

    if (count == 0) return 0.0;

    double AAC = sum_abs / count;
    double RMS = sqrt(sum_sq / count);

    if (strcmp(metric, "AAC") == 0)
        return AAC * 100.0;
    else if (strcmp(metric, "RMS") == 0)
        return RMS * 100.0;
    else if (strcmp(metric, "GM") == 0)
        return sqrt(AAC * RMS) * 100.0;
    else {
        printf("Unknown metric: %s (use AAC, RMS, GM)\n", metric);
        return 0.0;
    }
}

MatrixCollection* select_top_designs(int m, int z, int zeros, MatrixCollection* mc_in, double percent) {
    int n = mc_in->num_matrices;
    double* GM_II = malloc(n * sizeof(double));
    double* GM_QI = malloc(n * sizeof(double));
    double* GM_QQ = malloc(n * sizeof(double));
    int* indices = malloc(n * sizeof(int));
    for (int i = 0; i < n; i++) indices[i] = i;

    for (int i = 0; i < n; i++) {
        int** model = build_model_matrix(mc_in->data[i], m, z, zeros);
        GM_II[i] = correlation_metric(model, 2*m, z, "II", "GM");
        GM_QI[i] = correlation_metric(model, 2*m, z, "QI", "GM");
        GM_QQ[i] = correlation_metric(model, 2*m, z, "QQ", "GM");
        free_matrix(model, 2*m);
    }

    for (int i = 0; i < n-1; i++) {
        int best = i;
        for (int j = i+1; j < n; j++) {
            if (GM_II[j] < GM_II[best] ||
    (GM_II[j] == GM_II[best] && GM_QI[j] < GM_QI[best]) ||
    (GM_II[j] == GM_II[best] && GM_QI[j] == GM_QI[best] && GM_QQ[j] < GM_QQ[best])) {
                best = j;
            }
        }
        if (best != i) {
            double tmp; int tmp_idx;
            tmp = GM_II[i]; GM_II[i] = GM_II[best]; GM_II[best] = tmp;
            tmp = GM_QI[i]; GM_QI[i] = GM_QI[best]; GM_QI[best] = tmp;
            tmp = GM_QQ[i]; GM_QQ[i] = GM_QQ[best]; GM_QQ[best] = tmp;
            tmp_idx = indices[i]; indices[i] = indices[best]; indices[best] = tmp_idx;
        }
    }

    int n_select = (int)(percent / 100.0 * n + 0.5);
    if (n_select < 1) n_select = 1;

    MatrixCollection* mc_top = MatrixCollection_init(n_select, m, z);
    if (!mc_top) { free(GM_II); free(GM_QI); free(GM_QQ); free(indices); return NULL; }

    for (int i = 0; i < n_select; i++) {
        int idx = indices[i];
        for (int row = 0; row < m; row++)
            for (int col = 0; col < z; col++)
                mc_top->data[i][row][col] = mc_in->data[idx][row][col];
    }

    free(GM_II); free(GM_QI); free(GM_QQ); free(indices);
    return mc_top;
}

MatrixCollection* select_best_II_designs(int m, int z, int zeros, MatrixCollection* mc_in) {
    int n = mc_in->num_matrices;
    double* GM_II = malloc(n * sizeof(double));
    if (!GM_II) return NULL;

    for (int i = 0; i < n; i++) {
        int** model = build_model_matrix(mc_in->data[i], m, z, zeros);
        GM_II[i] = correlation_metric(model, 2*m, z, "II", "GM");
        free_matrix(model, 2*m);
    }

    double best_val = GM_II[0];
    for (int i = 1; i < n; i++) {
        if (GM_II[i] < best_val) best_val = GM_II[i];
    }

    int count = 0;
    for (int i = 0; i < n; i++) {
        if (GM_II[i] == best_val) count++;
    }

    MatrixCollection* mc_best = MatrixCollection_init(count, m, z);
    if (!mc_best) { free(GM_II); return NULL; }

    int pos = 0;
    for (int i = 0; i < n; i++) {
        if (GM_II[i] == best_val) {
            for (int row = 0; row < m; row++) {
                for (int col = 0; col < z; col++) {
                    mc_best->data[pos][row][col] = mc_in->data[i][row][col];
                }
            }
            pos++;
        }
    }

    free(GM_II);
    return mc_best;
}

MatrixCollection* select_kth_best_design(int m, int z, int zeros, MatrixCollection* mc_in, int k) {
    if (!mc_in || k < 1) return NULL;

    int n = mc_in->num_matrices;
    if (n == 0 || k > n) return NULL;

    double* GM_II = malloc(n * sizeof(double));
    double* GM_QI = malloc(n * sizeof(double));
    double* GM_QQ = malloc(n * sizeof(double));
    int* indices = malloc(n * sizeof(int));
    if (!GM_II || !GM_QI || !GM_QQ || !indices) {
        free(GM_II); free(GM_QI); free(GM_QQ); free(indices);
        return NULL;
    }

    for (int i = 0; i < n; i++) indices[i] = i;

    for (int i = 0; i < n; i++) {
        int** model = build_model_matrix(mc_in->data[i], m, z, zeros);
        GM_II[i] = correlation_metric(model, 2*m, z, "II", "GM");
        GM_QI[i] = correlation_metric(model, 2*m, z, "QI", "GM");
        GM_QQ[i] = correlation_metric(model, 2*m, z, "QQ", "GM");
        free_matrix(model, 2*m);
    }

    for (int i = 0; i < n-1; i++) {
        int best = i;
        for (int j = i+1; j < n; j++) {
            if (GM_II[j] < GM_II[best] ||
               (GM_II[j] == GM_II[best] && GM_QI[j] < GM_QI[best]) ||
               (GM_II[j] == GM_II[best] && GM_QI[j] == GM_QI[best] && GM_QQ[j] < GM_QQ[best])) {
                best = j;
            }
        }
        if (best != i) {
            double tmp; int tmp_idx;
            tmp = GM_II[i]; GM_II[i] = GM_II[best]; GM_II[best] = tmp;
            tmp = GM_QI[i]; GM_QI[i] = GM_QI[best]; GM_QI[best] = tmp;
            tmp = GM_QQ[i]; GM_QQ[i] = GM_QQ[best]; GM_QQ[best] = tmp;
            tmp_idx = indices[i]; indices[i] = indices[best]; indices[best] = tmp_idx;
        }
    }

    int idx = indices[k-1];
    printf("The %d-th best design is design #%d in the original collection.\n", k, idx + 1);
    MatrixCollection* mc_out = MatrixCollection_init(1, m, z);
    if (!mc_out) {
        free(GM_II); free(GM_QI); free(GM_QQ); free(indices);
        return NULL;
    }

    for (int row = 0; row < m; row++) {
        for (int col = 0; col < z; col++) {
            mc_out->data[0][row][col] = mc_in->data[idx][row][col];
        }
    }

    free(GM_II); free(GM_QI); free(GM_QQ); free(indices);
    return mc_out;
}
MatrixCollection* file_to_MC2(int m, int z, int zeros, const char* base_folder);
MatrixCollection* load_from_folder(const char* folder_path, int m, int z) {
    DIR *dir = opendir(folder_path);
    if (!dir) { perror("[ERROR] opendir"); return NULL; }
    struct dirent *entry;
    int file_count = 0;
    while ((entry = readdir(dir)) != NULL) {
        if (entry->d_type != DT_DIR && strcmp(entry->d_name, ".") != 0 && strcmp(entry->d_name, "..") != 0) file_count++;
    }
    closedir(dir);
    if (file_count < 1) return NULL;

    MatrixCollection *mc = MatrixCollection_init(file_count, m, z);
    dir = opendir(folder_path);
    int idx = 0;
    while ((entry = readdir(dir)) != NULL) {
        if (entry->d_type == DT_DIR) continue;
        if (strcmp(entry->d_name, ".") == 0 || strcmp(entry->d_name, "..") == 0) continue;
        char filepath[1024];
        snprintf(filepath, sizeof(filepath), "%s/%s", folder_path, entry->d_name);
        FILE *fp = fopen(filepath, "r");
        if (!fp) { closedir(dir); MatrixCollection_free(mc); return NULL; }
        for (int i = 0; i < m; i++)
            for (int j = 0; j < z; j++)
                if (fscanf(fp, "%d", &mc->data[idx][i][j]) != 1) {
                    fclose(fp); closedir(dir); MatrixCollection_free(mc); return NULL;
                }
        fclose(fp);
        idx++;
    }
    closedir(dir);
    return mc;
}
void validate_against_truth(const char* truth_folder, const char* partial_folder, int m, int z, int zeros) {
    MatrixCollection* truth   = load_from_folder(truth_folder, m, z);
    MatrixCollection* partial = load_from_folder(partial_folder, m, z);
    if (!truth || !partial) {
        printf("Failed to load folders.\n");
        return;
    }

    printf("\n=== Validation ===\n");
    printf("Ground truth: %d designs\n", truth->num_matrices);
    printf("Partial:      %d designs (%.1f%% of truth)\n\n",
           partial->num_matrices,
           100.0 * partial->num_matrices / truth->num_matrices);

    MatrixCollection* truth_sorted = select_top_designs(m, z, zeros, truth, 100.0);

    int N_values[] = {1, 5, 10, 32};
    for (int idx = 0; idx < 4; idx++) {
        int N = N_values[idx];
        if (N > truth_sorted->num_matrices) N = truth_sorted->num_matrices;
        int hits = 0;
        for (int rank = 0; rank < N; rank++) {
            for (int i = 0; i < partial->num_matrices; i++) {
                if (is_isomorphic2(truth_sorted->data[rank], partial->data[i], m, z)) {
                    hits++;
                    break;
                }
            }
        }
        printf("Top-%-3d recall: %d / %d = %.1f%%\n",
               N, hits, N, 100.0 * hits / N);
    }

    MatrixCollection_free(truth);
    MatrixCollection_free(partial);
    MatrixCollection_free(truth_sorted);
}

bool matrix_in_collection(int** matrix, MatrixCollection* mc, int rows, int cols) {
    for (int i = 0; i < mc->num_matrices; i++) {
        if (matrices_equal(matrix, mc->data[i], rows, cols)) {
            return true;
        }
    }
    return false;
}

bool MatrixCollection_equal(MatrixCollection* mc1, MatrixCollection* mc2) {

    if (mc1 == NULL && mc2 == NULL) return true;
    if (mc1 == NULL || mc2 == NULL) return false;

    if (mc1->num_matrices != mc2->num_matrices ||
        mc1->rows != mc2->rows ||
        mc1->cols != mc2->cols) {
        return false;
    }

    if (mc1->num_matrices == 0 && mc2->num_matrices == 0) return true;

    for (int i = 0; i < mc1->num_matrices; i++) {
        if (!matrix_in_collection(mc1->data[i], mc2, mc1->rows, mc1->cols)) {
            return false;
        }
    }

    for (int i = 0; i < mc2->num_matrices; i++) {
        if (!matrix_in_collection(mc2->data[i], mc1, mc2->rows, mc2->cols)) {
            return false;
        }
    }

    return true;
}

MatrixCollection* MatrixCollection_copy(const MatrixCollection *mc_in) {
    if (mc_in == NULL) return NULL;

    MatrixCollection *mc_out = MatrixCollection_init(
        mc_in->num_matrices, mc_in->rows, mc_in->cols
    );
    if (!mc_out) return NULL;

    for (int m = 0; m < mc_in->num_matrices; m++) {
        for (int i = 0; i < mc_in->rows; i++) {
            for (int j = 0; j < mc_in->cols; j++) {
                mc_out->data[m][i][j] = mc_in->data[m][i][j];
            }
        }
    }

    return mc_out;
}

MatrixCollection* enumerate_WM(const char* base_folder, int m, int k, int z, MatrixCollection* pre, int* count_1, int* counter, int* counter2) {
    MatrixCollection* col_out = (MatrixCollection*)malloc(sizeof(MatrixCollection));
    if (!col_out) return NULL;

    col_out->num_matrices = 0;
    col_out->rows = m;
    col_out->cols = z + 1;
    col_out->data = NULL;

    MatrixCollection* col_out_vf = (MatrixCollection*)malloc(sizeof(MatrixCollection));
    if (!col_out_vf) return NULL;

    col_out_vf->num_matrices = 0;
    col_out_vf->rows = m;
    col_out_vf->cols = z + 1;
    col_out_vf->data = NULL;

    if (!pre || pre->num_matrices == 0) {
        return col_out;
    }

    clock_t start_time, end_time;
    double elapsed_first = 0.0;
    int forecast_done = 0;

    MatrixCollection* prev = MatrixCollection_copy(pre);

    int nb_iter = prev->num_matrices;
    for (int i = 0; i < prev->num_matrices; i++) {
        int local_index;
        (*counter2)++;
        printf("We are running through matrix N°%d \n", *counter2);
        if(i == 0){
            start_time = clock();
        }
        int** matrix = (int**)malloc(m * sizeof(int*));
        if (!matrix) {
            MatrixCollection_free(prev);
        }
        for (int j = 0; j < m; j++) {
            matrix[j] = (int*)malloc((z + 1) * sizeof(int));
            if (!matrix[j]) {
                for (int k = 0; k < j; k++) free(matrix[k]);
                free(matrix);
                MatrixCollection_free(prev);
            }

            memcpy(matrix[j], prev->data[i][j], (z + 1) * sizeof(int));
        }

        if (count_zeros_in_prefix(extract_column(matrix, m, z), m - k) == m - k){

            int** cand_cols = generate_balanced_columns(k, count_1);

            if (!cand_cols) {
                printf("ERROR: generate_balanced_columns returned NULL\n");
                free_matrix(matrix, m);
                continue;
            }

            int** left_part = extract_columns(matrix, m, 0, z - 1);
            if (!left_part) {
                printf("ERROR: extract_columns returned NULL\n");
                continue;
            }

            int* last_col = extract_column(matrix, m, z);

            for (int j = 0; j < *count_1; j++) {
                int* vec_temp = (int*)malloc((k) * sizeof(int));
                if (!vec_temp) {
                    perror("Failed to allocate vec_temp");
                    continue;
                }
                for (int l = 0; l < k; l++) {
                    vec_temp[l] = cand_cols[l][j];
                }

                int* replaced_col = replace_ones_with_vector(last_col, vec_temp, m, m - k);
                free(vec_temp);

                int** final_mat = append_column(left_part, m, z, replaced_col);

                bool is_iso = false;

                filter_non_isomorphic_and_orthogonal2(final_mat, col_out, m, k, z + 1, is_iso);
                free(replaced_col);
                free_matrix(final_mat, m);
            }
            free(last_col);
            free_matrix(left_part, m);
            free_matrix(cand_cols, k);
        }
        else {
            int count_zeros = count_zeros_in_prefix(extract_column(matrix, m, z), m - k);

            int** cand_cols = generate_balanced_columns(2 * k - m + count_zeros, count_1);
            if (!cand_cols) {
                printf("ERROR: generate_balanced_columns returned NULL\n");
                free_matrix(matrix, m);
                continue;
            }

            int** left_part = extract_columns(matrix, m, 0, z - 1);
            if (!left_part) {
                printf("ERROR: extract_columns returned NULL\n");
                continue;
            }

            int* last_col = extract_column(matrix, m, z);

            for (int j = 0; j < *count_1; j++) {
                int* vec_temp = (int*)malloc((2 * k - m + count_zeros) * sizeof(int));
                if (!vec_temp) {
                    perror("Failed to allocate vec_temp");
                    continue;
                }
                for (int x = 0; x < 2 * k - m + count_zeros; x++) {
                    vec_temp[x] = cand_cols[x][j];
                }

                int** mat_out;
                int mat_nb = generate_vectors_from_binary_and_second_column(last_col, vec_temp, m, k, &mat_out);

                free(vec_temp);
                for(int y = 0; y < mat_nb; y++){
                    int** final_mat = append_column(left_part, m, z, mat_out[y]);

                    bool is_iso = false;
                    filter_non_isomorphic_and_orthogonal2(final_mat, col_out, m, k, z + 1, is_iso);
                    free_matrix(final_mat, m);
                }
            }
            free(last_col);
            free_matrix(left_part, m);
            free_matrix(cand_cols, 2 * k - m + count_zeros);
        }
        if (i == 0) {
            end_time = clock();
            elapsed_first = ((double)(end_time - start_time)) / CLOCKS_PER_SEC;

            double est_total = elapsed_first * nb_iter;
            printf("⏳ First iteration took %.2f seconds.\n", elapsed_first);
            printf("   Rough forecast for %d matrices: ~%.2f seconds (%.2f minutes)\n",
                   nb_iter, est_total, est_total/60.0);

            forecast_done = 1;
        }
    }

    MatrixCollection_savefile(base_folder, m, k, z + 1, col_out);

    *counter = col_out->num_matrices;

    return col_out;
}

void enum_WD(const char* base_folder, int m, int k, int z, int z_vf, MatrixCollection* prev_W) {
    MatrixCollection* col = NULL;
    MatrixCollection* tmp = NULL;
    MatrixCollection* W = NULL;
    int count = 0;
    int counter = 0;
    int counter2 = 0;

    struct timeval start, end;
    double gen_time, enum_time, total_time = 0.0;
    char log_path[1024];

    if (z == 1) {

        gettimeofday(&start, NULL);
        col = create_first_column(m, m - k);
        gettimeofday(&end, NULL);
        total_time += (end.tv_sec - start.tv_sec) + (end.tv_usec - start.tv_usec) / 1e6;
    } else {

        if (!prev_W) {
            fprintf(stderr, "Error: z > 0 but previous enumeration (prev_W) is NULL.\n");
            return;
        }
        col = prev_W;
    }

    gettimeofday(&start, NULL);
    tmp = gen_cols_vf(m, k, z, col);
    gettimeofday(&end, NULL);
    gen_time = (end.tv_sec - start.tv_sec) + (end.tv_usec - start.tv_usec) / 1e6;
    total_time += gen_time;

    if (z == 0) MatrixCollection_free(col);
    col = tmp;

    gettimeofday(&start, NULL);
    W = enumerate_WM(base_folder, m, k, z, col, &count, &counter, &counter2);
    gettimeofday(&end, NULL);
    enum_time = (end.tv_sec - start.tv_sec) + (end.tv_usec - start.tv_usec) / 1e6;
    total_time += enum_time;

    snprintf(log_path, sizeof(log_path),
            "%s/W_D_rows(%d)_weight(%d)_columns(%d)/execution_log.txt",
            base_folder, m, k, z + 1);

    FILE *log_file = fopen(log_path, "a");
    if (log_file) {
        if (ftell(log_file) == 0) {
            fprintf(log_file, "%-10s %-10s %-10s %-18s %-18s %-15s\n",
                    "Iteration", "z-value", "WM_count", "gen_cols_vf(s)",
                    "enumerate_WM(s)", "Total(s)");
        }
        fprintf(log_file, "%-10d %-10d %-10d %-18.6f %-18.6f %-15.6f\n",
                0, z + 1, counter2, gen_time, enum_time, total_time);
        fclose(log_file);
        printf("Logged initial z=%d (count_1=%d)\n", z, counter2);
    }

    for (int i = z + 1; i <= z_vf; i++) {
        gettimeofday(&start, NULL);
        tmp = gen_cols_vf(m, k, i, W);
        gettimeofday(&end, NULL);
        gen_time = (end.tv_sec - start.tv_sec) + (end.tv_usec - start.tv_usec) / 1e6;
        total_time += gen_time;

        MatrixCollection_free(col);
        col = tmp;

        count = 0;
        counter = 0;
        counter2 = 0;

        gettimeofday(&start, NULL);
        tmp = enumerate_WM(base_folder, m, k, i, col, &count, &counter, &counter2);
        gettimeofday(&end, NULL);
        enum_time = (end.tv_sec - start.tv_sec) + (end.tv_usec - start.tv_usec) / 1e6;
        total_time += enum_time;

        snprintf(log_path, sizeof(log_path),
                "%s/W_D_rows(%d)_weight(%d)_columns(%d)/execution_log.txt",
                base_folder, m, k, i + 1);

        log_file = fopen(log_path, "a");
        if (log_file) {
            if (ftell(log_file) == 0) {
                fprintf(log_file, "%-10s %-10s %-10s %-18s %-18s %-15s\n",
                        "Iteration", "z-value", "WM_count", "gen_cols_vf(s)",
                        "enumerate_WM(s)", "Total(s)");
            }
            fprintf(log_file, "%-10d %-10d %-10d %-18.6f %-18.6f %-15.6f\n",
                    i - z, i + 1, counter2, gen_time, enum_time, total_time);
            fclose(log_file);
            printf("Logged z=%d (count_1=%d)\n", i, counter2);
        }
        else {
            fprintf(stderr, "Failed to log z=%d: %s\n", i, strerror(errno));
        }

        MatrixCollection_free(W);
        W = tmp;
    }

    MatrixCollection_free(col);
    MatrixCollection_free(W);
    printf("Completed all iterations from z=%d to z_vf=%d\n", z, z_vf);
}

MatrixCollection* file_to_MC(int m, int z, int zeros, const char* base_folder) {
    char folder_path[512];
    char folder_name[256];
    int k = m - zeros;

    snprintf(folder_name, sizeof(folder_name), "W_D_rows(%d)_weight(%d)_columns(%d)", m, k, z);

    if (strlen(base_folder) == 0) {
        snprintf(folder_path, sizeof(folder_path), "%s", folder_name);
    } else {
        size_t len = strlen(base_folder);
        if (base_folder[len - 1] == '/' || base_folder[len - 1] == '\\') {
            snprintf(folder_path, sizeof(folder_path), "%s%s", base_folder, folder_name);
        } else {
            snprintf(folder_path, sizeof(folder_path), "%s/%s", base_folder, folder_name);
        }
    }

    DIR *dir = opendir(folder_path);
    if (!dir) {

        perror("[DEBUG] opendir");
        return NULL;
    }

    struct dirent *entry;
    int file_count = 0;
    while ((entry = readdir(dir)) != NULL) {
        if (entry->d_type != DT_DIR && strcmp(entry->d_name, ".") != 0 && strcmp(entry->d_name, "..") != 0) {

            file_count++;
        }
    }
    closedir(dir);

    if (file_count <= 1) {

        return NULL;
    }
    int num_matrices = file_count - 1;

    MatrixCollection *mc = MatrixCollection_init(num_matrices, m, z);

    dir = opendir(folder_path);
    assert(dir != NULL);

    int idx = 0;
    while ((entry = readdir(dir)) != NULL) {
        if (entry->d_type == DT_DIR) continue;
        if (strcmp(entry->d_name, ".") == 0 || strcmp(entry->d_name, "..") == 0) continue;

        if (idx >= num_matrices) {

            continue;
        }
        char filepath[1024];
        snprintf(filepath, sizeof(filepath), "%s/%s", folder_path, entry->d_name);

        FILE *fp = fopen(filepath, "r");
        if (!fp) {

            perror("[DEBUG] fopen");
            MatrixCollection_free(mc);
            closedir(dir);
            return NULL;
        }
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < z; j++) {
                if (fscanf(fp, "%d", &mc->data[idx][i][j]) != 1) {

                    fclose(fp);
                    MatrixCollection_free(mc);
                    closedir(dir);
                    return NULL;
                }
            }
        }

        fclose(fp);
        idx++;
    }
    closedir(dir);

    return mc;
}

MatrixCollection* file_to_MC2(int m, int z, int zeros, const char* base_folder) {
    char folder_path[512];
    char folder_name[256];
    int k = m - zeros;

    snprintf(folder_name, sizeof(folder_name), "W_D_rows(%d)_weight(%d)_columns(%d)", m, k, z);

    if (strlen(base_folder) == 0) {
        snprintf(folder_path, sizeof(folder_path), "%s", folder_name);
    } else {
        size_t len = strlen(base_folder);
        if (base_folder[len - 1] == '/' || base_folder[len - 1] == '\\') {
            snprintf(folder_path, sizeof(folder_path), "%s%s", base_folder, folder_name);
        } else {
            snprintf(folder_path, sizeof(folder_path), "%s/%s", base_folder, folder_name);
        }
    }

    DIR *dir = opendir(folder_path);
    if (!dir) {

        perror("[DEBUG] opendir");
        return NULL;
    }

    struct dirent *entry;
    int file_count = 0;
    while ((entry = readdir(dir)) != NULL) {
        if (entry->d_type != DT_DIR && strcmp(entry->d_name, ".") != 0 && strcmp(entry->d_name, "..") != 0) {

            file_count++;
        }
    }
    closedir(dir);

    if (file_count < 1) {

        return NULL;
    }
    int num_matrices = file_count;

    MatrixCollection *mc = MatrixCollection_init(num_matrices, m, z);

    dir = opendir(folder_path);
    assert(dir != NULL);

    int idx = 0;
    while ((entry = readdir(dir)) != NULL) {
        if (entry->d_type == DT_DIR) continue;
        if (strcmp(entry->d_name, ".") == 0 || strcmp(entry->d_name, "..") == 0) continue;

        if (idx >= num_matrices) {

            continue;
        }
        char filepath[1024];
        snprintf(filepath, sizeof(filepath), "%s/%s", folder_path, entry->d_name);

        FILE *fp = fopen(filepath, "r");
        if (!fp) {

            perror("[DEBUG] fopen");
            MatrixCollection_free(mc);
            closedir(dir);
            return NULL;
        }
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < z; j++) {
                if (fscanf(fp, "%d", &mc->data[idx][i][j]) != 1) {

                    fclose(fp);
                    MatrixCollection_free(mc);
                    closedir(dir);
                    return NULL;
                }
            }
        }

        fclose(fp);
        idx++;
    }
    closedir(dir);

    return mc;
}

MatrixCollection* iso_save(int m, int z, int zeros, const char* input_folder, const char* out_folder){
    MatrixCollection* mc_in = file_to_MC(m, z, zeros, input_folder);
    if (!mc_in || mc_in->num_matrices == 0) {
        printf("No matrices found in folder %s\n", input_folder);
        return NULL;
    }
    MatrixCollection* mc_out = MatrixCollection_init(0, m, z);
    if (!mc_out) {
        MatrixCollection_free(mc_in);
        return NULL;
    }
    for (int idx = 0; idx < mc_in->num_matrices; idx++) {
        int** matrix = mc_in->data[idx];
        igraph_bool_t is_iso = false;
        filter_non_isomorphic_and_orthogonal2(matrix, mc_out, m, m - zeros, z, is_iso);
    }
    MatrixCollection_savefile(out_folder, m, m - zeros, z, mc_out);
    MatrixCollection_free(mc_in);
    return mc_out;
}

void test_case(){

    MatrixCollection *collection = MatrixCollection_init(3, 4, 5);
    for (int m = 0; m < collection->num_matrices; m++) {
        for (int i = 0; i < collection->rows; i++) {
            for (int j = 0; j < collection->cols; j++) {
                collection->data[m][i][j] = m + i + j * 2;
            }
        }
    }
    MatrixCollection_print(collection);
    MatrixCollection_free(collection);

    int k = 20;
    int count = 0;
    int** columns = generate_balanced_columns(k, &count);

    for (int i = 0; i < k; i++) free(columns[i]);
    free(columns);
}

int** create_matrix_of_ones(int rows, int cols) {
    int** matrix = malloc(rows * sizeof(int*));
    if (matrix == NULL) {
        perror("malloc failed");
        exit(EXIT_FAILURE);
    }

    for (int i = 0; i < rows; i++) {
        matrix[i] = malloc(cols * sizeof(int));
        if (matrix[i] == NULL) {
            perror("malloc failed");
            exit(EXIT_FAILURE);
        }
        for (int j = 0; j < cols; j++) {
            matrix[i][j] = 1;
        }
    }
    return matrix;
}

void test_save(int m, int k, const char* folder, int z){
    int** matrix = alloc_matrix(m, z);
    matrix = create_matrix_of_ones(m, z);
    save_file_with_m_k(folder, m, k, z, 2, matrix, m, z);
}

int** combine_vertical(int** A, int rowsA, int** B, int rowsB, int cols) {
    int total_rows = rowsA + rowsB;
    int** C = malloc(total_rows * sizeof(int*));
    for (int i = 0; i < rowsA; i++) {
        C[i] = malloc(cols * sizeof(int));
        memcpy(C[i], A[i], cols * sizeof(int));
    }
    for (int i = 0; i < rowsB; i++) {
        C[rowsA + i] = malloc(cols * sizeof(int));
        memcpy(C[rowsA + i], B[i], cols * sizeof(int));
    }
    return C;
}

void cross_weighing_designs(const char* input_folder, const char* output_folder, int m, int z, int zeros, bool duplicate) {
    MatrixCollection* mc_in = file_to_MC2(m, z, zeros, input_folder);
    if (!mc_in || mc_in->num_matrices == 0) {
        printf("No matrices found in folder %s\n", input_folder);
        return;
    }
    MatrixCollection* mc_out = MatrixCollection_init(0, 2 * m, z);
    if (!mc_out) {
        MatrixCollection_free(mc_in);
        return;
    }
    for(int i = 0; i < mc_in->num_matrices; i++){
        for(int j = i; j < mc_in->num_matrices; j++){
            if(duplicate == 0 && matrices_equal(mc_in->data[i], mc_in->data[j], m, z)){
                continue;
            }
            int** matrix = combine_vertical(mc_in->data[i], m, mc_in->data[j], m, z);
            print_matrix(matrix, 2 * m, z);
            printf("\n \n");
            igraph_bool_t is_iso = false;
            filter_non_isomorphic_and_orthogonal2(matrix, mc_out, 2 * m, 2 * (m - zeros), z, is_iso);
        }
    }
    MatrixCollection_savefile(output_folder, 2 * m, 2 * (m - zeros), z, mc_out);
    MatrixCollection_free(mc_in);
}

static inline void swap(int *a, int *b) {
    int tmp = *a;
    *a = *b;
    *b = tmp;
}

static void permute_columns(int **matrix, int rows, int cols, int *perm, int **dest) {
    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            dest[i][j] = matrix[i][perm[j]];
        }
    }
}

static void generate_permutations(int **matrix, int rows, int cols, int *perm, int start, MatrixCollection *mc) {
    if (start == cols) {
        int **new_matrix = malloc(rows * sizeof(int *));
        for (int i = 0; i < rows; i++) {
            new_matrix[i] = malloc(cols * sizeof(int));
        }

        permute_columns(matrix, rows, cols, perm, new_matrix);

        MatrixCollection_append(mc, new_matrix);

        return;
    }

    for (int i = start; i < cols; i++) {
        swap(&perm[start], &perm[i]);
        generate_permutations(matrix, rows, cols, perm, start + 1, mc);
        swap(&perm[start], &perm[i]);
    }
}

MatrixCollection* all_matrix_column_permutations(MatrixCollection *mc_in) {
    if (!mc_in || mc_in->num_matrices == 0) return NULL;

    int rows = mc_in->rows;
    int cols = mc_in->cols;

    MatrixCollection *mc_out = MatrixCollection_init(0, rows, cols);
    if (!mc_out) return NULL;

    int *perm = malloc(cols * sizeof(int));
    for (int i = 0; i < cols; i++) perm[i] = i;

    for (int k = 0; k < mc_in->num_matrices; k++) {
        generate_permutations(mc_in->data[k], rows, cols, perm, 0, mc_out);
    }

    free(perm);
    return mc_out;
}

int** copy_matrix(int **A, int m, int n) {

    int **B = malloc(m * sizeof(int*));
    if (!B) return NULL;

    for (int i = 0; i < m; i++) {
        B[i] = malloc(n * sizeof(int));
        if (!B[i]) {

            for (int k = 0; k < i; k++) free(B[k]);
            free(B);
            return NULL;
        }

        for (int j = 0; j < n; j++) {
            B[i][j] = A[i][j];
        }
    }

    return B;
}

void bigger_WM(const char* input_folder1, const char* input_folder2, const char* output_folder, int m1, int z, int zeros1, int m2, int zeros2){
    if (m2 == 0){
        MatrixCollection* mc_in1 = file_to_MC2(m1, z, zeros1, input_folder1);
        MatrixCollection* temp1 = MatrixCollection_copy(select_kth_best_design(m1, z, zeros1, mc_in1, 1));
        MatrixCollection_savefile(output_folder, m1, m1 - zeros1, z, temp1);
        int** model = build_model_matrix(temp1->data[0], m1 + m2, z, m1 + m2 - zeros1);
        double GM_II1 = correlation_metric(model, 2*(m1 + m2), z, "II", "RMS");
        double GM_QI1 = correlation_metric(model, 2*(m1 + m2), z, "QI", "RMS");
        double GM_QQ1 = correlation_metric(model, 2*(m1 + m2), z, "QQ", "RMS");
        double GM_II2 = correlation_metric(model, 2*(m1 + m2), z, "II", "AAC");
        double GM_QI2 = correlation_metric(model, 2*(m1 + m2), z, "QI", "AAC");
        double GM_QQ2 = correlation_metric(model, 2*(m1 + m2), z, "QQ", "AAC");
        printf("\n The RMS for the II, QI and QQ are : (%lf; %lf; %lf) \n", GM_II1, GM_QI1, GM_QQ1);
        printf("\n The AAC for the II, QI and QQ are : (%lf; %lf; %lf) \n", GM_II2, GM_QI2, GM_QQ2);
        free_matrix(model, 2 * (m1 + m2));
        return;
    }
    if(m1 == m2 && zeros1 == zeros2){
        MatrixCollection* mc_in1 = file_to_MC2(m1, z, zeros1, input_folder1);
        MatrixCollection* temp1 = MatrixCollection_copy(select_kth_best_design(m1, z, zeros1, mc_in1, 1));
        MatrixCollection* temp2 = MatrixCollection_copy(select_kth_best_design(m2, z, zeros2, mc_in1, 2));
        printf("The number of matrices in temp2 is : %d", temp2->num_matrices);
        MatrixCollection* mc_out = MatrixCollection_init(0, m1 + m2, z);
        int count = 0;
        printf("%d", temp1 ->num_matrices);
        printf("%d", temp2 ->num_matrices);
        for(int i = 0; i < temp1->num_matrices; i++){
            for(int j = 0; j < temp2->num_matrices; j++){
                int** matrix = combine_vertical(temp1->data[i], m1, temp2->data[j], m2, z);
                igraph_bool_t is_iso = false;
                count++;
                filter_non_isomorphic_and_orthogonal2(matrix, mc_out, m1 + m2, m1 + m2 - zeros1 - zeros2, z, is_iso);
            }
        }

        printf("%d", count);

        MatrixCollection* mc_temp = select_kth_best_design(m1 + m2, z, m1 + m2 - zeros1 - zeros2, mc_out, 1);
        MatrixCollection_savefile(output_folder, m1 + m2, m1 + m2 - zeros1 - zeros2, z, mc_temp);
        int** model = build_model_matrix(mc_temp->data[0], m1 + m2, z, m1 + m2 - zeros1 - zeros2);
        double GM_II1 = correlation_metric(model, 2*(m1 + m2), z, "II", "RMS");
        double GM_QI1 = correlation_metric(model, 2*(m1 + m2), z, "QI", "RMS");
        double GM_QQ1 = correlation_metric(model, 2*(m1 + m2), z, "QQ", "RMS");
        double GM_II2 = correlation_metric(model, 2*(m1 + m2), z, "II", "AAC");
        double GM_QI2 = correlation_metric(model, 2*(m1 + m2), z, "QI", "AAC");
        double GM_QQ2 = correlation_metric(model, 2*(m1 + m2), z, "QQ", "AAC");
        printf("\n The RMS for the II, QI and QQ are : (%lf; %lf; %lf) \n", GM_II1, GM_QI1, GM_QQ1);
        printf("\n The AAC for the II, QI and QQ are : (%lf; %lf; %lf) \n", GM_II2, GM_QI2, GM_QQ2);
        free_matrix(model, 2 * (m1 + m2));
        MatrixCollection_free(mc_in1);
        MatrixCollection_free(mc_out);
        MatrixCollection_free(mc_temp);
        return;
    }
    MatrixCollection* mc_in1 = file_to_MC2(m1, z, zeros1, input_folder1);
    MatrixCollection* mc_in2 = file_to_MC2(m2, z, zeros2, input_folder2);
    if (!mc_in1 || mc_in1->num_matrices == 0) {
        printf("No matrices found in folder %s\n", input_folder1);
        return;
    }
    if (!mc_in2 || mc_in2->num_matrices == 0) {
        printf("No matrices found in folder %s\n", input_folder2);
        return;
    }
    MatrixCollection* mc_out = MatrixCollection_init(0, m1 + m2, z);
    if (!mc_out) {
        MatrixCollection_free(mc_in1);
        MatrixCollection_free(mc_in2);
        return;
    }

    MatrixCollection* temp1 = MatrixCollection_copy(select_kth_best_design(m1, z, zeros1, mc_in1, 1));
    MatrixCollection* temp2 = MatrixCollection_copy(select_kth_best_design(m2, z, zeros2, mc_in2, 1));

    int count = 0;
    printf("%d", temp1 ->num_matrices);
    printf("%d", temp2 ->num_matrices);
    for(int i = 0; i < temp1->num_matrices; i++){
        for(int j = 0; j < temp2->num_matrices; j++){
            int** matrix = combine_vertical(temp1->data[i], m1, temp2->data[j], m2, z);
            igraph_bool_t is_iso = false;
            count++;
            filter_non_isomorphic_and_orthogonal2(matrix, mc_out, m1 + m2, m1 + m2 - zeros1 - zeros2, z, is_iso);
        }
    }
    printf("%d", count);

    MatrixCollection* mc_temp = select_kth_best_design(m1 + m2, z, m1 + m2 - zeros1 - zeros2, mc_out, 1);
    MatrixCollection_savefile(output_folder, m1 + m2, m1 + m2 - zeros1 - zeros2, z, mc_temp);
    int** model = build_model_matrix(mc_temp->data[0], m1 + m2, z, m1 + m2 - zeros1 - zeros2);
    double GM_II1 = correlation_metric(model, 2*(m1 + m2), z, "II", "RMS");
    double GM_QI1 = correlation_metric(model, 2*(m1 + m2), z, "QI", "RMS");
    double GM_QQ1 = correlation_metric(model, 2*(m1 + m2), z, "QQ", "RMS");
    double GM_II2 = correlation_metric(model, 2*(m1 + m2), z, "II", "AAC");
    double GM_QI2 = correlation_metric(model, 2*(m1 + m2), z, "QI", "AAC");
    double GM_QQ2 = correlation_metric(model, 2*(m1 + m2), z, "QQ", "AAC");
    printf("\n The RMS for the II, QI and QQ are : (%lf; %lf; %lf) \n", GM_II1, GM_QI1, GM_QQ1);
    printf("\n The AAC for the II, QI and QQ are : (%lf; %lf; %lf) \n", GM_II2, GM_QI2, GM_QQ2);
    free_matrix(model, 2 * (m1 + m2));
    MatrixCollection_free(mc_in1);
    MatrixCollection_free(mc_in2);
    MatrixCollection_free(mc_out);
    MatrixCollection_free(mc_temp);
}
void bigger_WM2(const char* input_folder1, const char* input_folder2, const char* output_folder, int m1, int z, int zeros1, int m2, int zeros2){
    MatrixCollection* mc_in1 = file_to_MC2(m1, z, zeros1, input_folder1);
    MatrixCollection* mc_in2 = file_to_MC2(m2, z, zeros2, input_folder2);
    if (!mc_in1 || mc_in1->num_matrices == 0) {
        printf("No matrices found in folder %s\n", input_folder1);
        return;
    }
    if (!mc_in2 || mc_in2->num_matrices == 0) {
        printf("No matrices found in folder %s\n", input_folder2);
        return;
    }
    MatrixCollection* mc_out = MatrixCollection_init(0, m1 + m2, z);
    if (!mc_out) {
        MatrixCollection_free(mc_in1);
        MatrixCollection_free(mc_in2);
        return;
    }
    int** best = combine_vertical(mc_in1->data[0], m1, mc_in2->data[0], m2, z);
    int** model_b = build_model_matrix(best, m1 + m2, z, m1 + m2 - zeros1 - zeros2);
    double GM_II1 = correlation_metric(model_b, 2*(m1 + m2), z, "II", "GM");
    double GM_QI1 = correlation_metric(model_b, 2*(m1 + m2), z, "QI", "GM");
    double GM_QQ1 = correlation_metric(model_b, 2*(m1 + m2), z, "QQ", "GM");
    for(int i = 0; i < mc_in1->num_matrices; i++){
        for(int j = i; j < mc_in2->num_matrices; j++){
            int** matrix = combine_vertical(mc_in1->data[i], m1, mc_in2->data[j], m2, z);
            int** model = build_model_matrix(matrix, m1 + m2, z, m1 + m2 - zeros1 - zeros2);
            double GM_II2 = correlation_metric(model, 2*(m1 + m2), z, "II", "GM");
            double GM_QI2 = correlation_metric(model, 2*(m1 + m2), z, "QI", "GM");
            double GM_QQ2 = correlation_metric(model, 2*(m1 + m2), z, "QQ", "GM");
            if(GM_II2 < GM_II1){
                best = copy_matrix(matrix, m1 + m2, z);
                GM_II1 = GM_II2;
                GM_QI1 = GM_QI2;
                GM_QQ1 = GM_QQ2;
            }
        }
    }
    MatrixCollection_savefile(output_folder, m1 + m2, m1 + m2 - zeros1 - zeros2, z, MatrixCollection_from_single(best, m1 + m2, z));

}

void print_peak_memory(int m, int z) {
    struct rusage usage;
    getrusage(RUSAGE_SELF, &usage);
    printf("MEMORY m=%d z=%d peak_RSS_KB=%ld peak_RSS_MB=%.2f\n",
           m, z, usage.ru_maxrss, usage.ru_maxrss / 1024.0);
    fflush(stdout);
}

int main() {

    const char* base_folder = "Enum_Weighing_Designs";
    const char* out_folder = "Enum_Weighing_Designs_iso";
    const char* output_folder = "Enum_Weighing_Designs_BWM_iso";
    const char* of = "Enum_Weighing_Designs_model_mat";
    int m_min, m_max, k, z, z_vf, z_add, iter;
    double percent;
    char input[7];
    printf("Enter mode (enum / iso / bigWDs / model): ");
    scanf("%9s", input);

    MatrixCollection* out;
    if (strcmp(input, "enum") == 0){
        printf("Enter partial(1) or total(0) : ");
        scanf("%d", &iter);
        printf("Enter the number of percentage (1-100) : ");
        scanf("%lf", &percent);
        printf("Enter minimum m : ");
        scanf("%d", &m_min);
        printf("Enter maximum m : ");
        scanf("%d", &m_max);
        printf("Enter the number of zeros : ");
        scanf("%d", &k);
        printf("Enter z : ");
        scanf("%d", &z_add);
        for(int l = m_min; l <= m_max; l++){
            z_vf = l - 1;
            if(z_add <= 2) {
                enum_WD(base_folder, l, l - k, 1, z_vf, NULL);
            }
            else {

                out = file_to_MC2(l, z_add - 1, k, out_folder);
                if (iter == 0){
                    enum_WD(base_folder, l, l - k, z_add - 1, z_add - 1, out);
                }
                else{
                    MatrixCollection* temp = select_top_designs(l, z_add - 1, l - k, out, percent);
                    MatrixCollection* tmp = gen_cols_vf(l, l - k, z_add - 1, temp);

                    MatrixCollection* col = tmp;
                    int count = 0;
                    int counter = 0;
                    int counter2 = 0;
                    tmp = enumerate_WM(base_folder, l, l - k, z_add - 1, col, &count, &counter, &counter2);
                    iter = 0;
                    break;
                }
            }
            print_peak_memory(l, z_add);
        }
    }
    if (strcmp(input, "iso") == 0){
        printf("Enter m : ");
        scanf("%d", &m_min);
        printf("Enter the number of zeros : ");
        scanf("%d", &k);
        for (int i = 2; i < m_min + 1; i++){
            out = iso_save(m_min, i, k, base_folder, out_folder);
        }
    }

    if (strcmp(input, "bigWDs") == 0){

        int m1, m2, k1, k2, z;
        printf("Enter m1 : ");
        scanf("%d", &m1);
        printf("Enter m2 : ");
        scanf("%d", &m2);
        printf("Enter the number of zeros 1: ");
        scanf("%d", &k1);
        printf("Enter the number of zeros 2: ");
        scanf("%d", &k2);
        printf("Enter z : ");
        scanf("%d", &z);
        bigger_WM(out_folder, out_folder, output_folder, m1, z, k1, m2, k2);
    }
    if(strcmp(input, "add") == 0){
        printf("Enter minimum m : ");
        scanf("%d", &m_min);
        printf("Enter the number of zeros : ");
        scanf("%d", &k);
        printf("Enter z : ");
        scanf("%d", &z_add);
        MatrixCollection* mc_in1 = file_to_MC2(m_min, z_add, k, out_folder);
        MatrixCollection* out = select_kth_best_design(m_min, z_add, k, mc_in1, 1);

    }
    if(strcmp(input, "eq") == 0){
        int **A = (int*[]) {
            (int[]){ 0,  0,  1,  1,  1,  1,  0 },
            (int[]){ 0, -1,  0, -1,  1,  0, -1 },
            (int[]){ 0, -1,  1,  0,  0, -1,  1 },
            (int[]){ 1,  0,  0, -1,  0,  1,  1 },
            (int[]){ 1,  0,  1,  0, -1,  0, -1 },
            (int[]){ 1,  1,  0,  0,  1, -1,  0 },
            (int[]){ 1, -1, -1,  1,  0,  0,  0 }
        };
        int **B = (int*[]) {
            (int[]){  1,  0,  0, -1,  1, -1,  0 },
            (int[]){  0,  1,  0,  0, -1, -1, -1 },
            (int[]){  1,  0,  1,  0,  0,  1, -1 },
            (int[]){  1,  1,  0,  1,  0,  0,  1 },
            (int[]){ -1,  1,  1,  0,  1,  0,  0 },
            (int[]){  0,  1, -1, -1,  0,  1,  0 },
            (int[]){  0,  0,  1, -1, -1,  0,  1 }
        };

        igraph_bool_t b = is_isomorphic2(A, B, 7, 7);
        if (b == true){
            printf("iso");
        }
    }
    if (strcmp(input, "validate") == 0) {
        char truth_folder[512], partial_folder[512];
        int m, z, zeros;
        printf("Enter truth folder path: ");
        scanf("%511s", truth_folder);
        printf("Enter partial folder path: ");
        scanf("%511s", partial_folder);
        printf("Enter m: ");      scanf("%d", &m);
        printf("Enter z: ");      scanf("%d", &z);
        printf("Enter zeros: ");  scanf("%d", &zeros);
        validate_against_truth(truth_folder, partial_folder, m, z, zeros);
    }
    return 0;
}
