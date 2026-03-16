#include <stdio.h>
#include <stdlib.h>
#define SDL_MAIN_USE_CALLBACKS 1
#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <float.h>

typedef enum {
    BC_DIRICHLET,
    BC_NEWMANN,
    BC_CONVECTION,
} BCType;

typedef struct {
    BCType type;
    float Twall;
    float q;
    float h;
    float Tinf;
} Boundary;

typedef enum {
    SOLVER_JACOBI,
    SOLVER_GAUSS_SEIDEL,
    SOLVER_SOR
} SolverType;

SolverType solver = SOLVER_SOR;
float omega = 1.7f;

static SDL_Window *window = NULL;
static SDL_Renderer *renderer = NULL;
bool paused = true;
int m = 150, n = 150, cell = 4;
float k = 1.0f, dx = 1.0f;
float *T = NULL;
float *next = NULL;
Boundary top = {BC_DIRICHLET, 1, 0, 0, 0};
Boundary bottom = {BC_DIRICHLET, 0, 0, 0, 0};
Boundary left = {BC_DIRICHLET, 0, 0, 0, 0};
Boundary right = {BC_DIRICHLET, 0, 0, 0, 0};

#define IDX(i,j) ((i)*n + (j))

void init(float *T, int m, int n)
{
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {T[IDX(i,j)] = 0;}
    }
}

void step_solver(float *T, float *next, int m, int n)
{
    for (int i = 1; i < m - 1; i++) {
        for (int j = 1; j < n - 1; j++) {

            float avg =
                (T[IDX(i+1,j)] +
                 T[IDX(i-1,j)] +
                 T[IDX(i,j+1)] +
                 T[IDX(i,j-1)]) * 0.25f;

            if (solver == SOLVER_JACOBI) {
                next[IDX(i,j)] = avg;
            }

            else if (solver == SOLVER_GAUSS_SEIDEL) {
                T[IDX(i,j)] = avg;
            }

            else if (solver == SOLVER_SOR) {
                float old = T[IDX(i,j)];
                T[IDX(i,j)] = (1.0f - omega) * old + omega * avg;
            }
        }
    }
}

void apply_bc(float *T, int m, int n)
{
    for (int i = 0; i < m; i++) {

        switch (top.type) {
        case BC_DIRICHLET:
            T[IDX(i,n-1)] = top.Twall;
            break;
        case BC_NEWMANN:
            T[IDX(i,n-1)] = T[IDX(i,n-2)] + top.q * (dx/k);
            break;
        case BC_CONVECTION:
            T[IDX(i,n-1)] = (k * T[IDX(i,n-2)] + top.h * top.Tinf *dx)/(k + top.h * dx);
            break;
        default : break;
        }

        switch (bottom.type) {
        case BC_DIRICHLET:
            T[IDX(i,0)] = bottom.Twall;
            break;
        case BC_NEWMANN:
            T[IDX(i,0)] = T[IDX(i,1)] + bottom.q * (dx/k);
            break;
        case BC_CONVECTION:
            T[IDX(i,0)] = (k * T[IDX(i,1)] + bottom.h * bottom.Tinf *dx)/(k + bottom.h * dx);
            break;
        default : break;
        }
    }

    for (int j = 0; j < n; j++) {

        switch (left.type) {
        case BC_DIRICHLET:
            T[IDX(0,j)] = left.Twall;
            break;
        case BC_NEWMANN:
            T[IDX(0,j)] = T[IDX(1,j)] + left.q * (dx/k);
            break;
        case BC_CONVECTION:
            T[IDX(0,j)] = (k * T[IDX(1,j)] + left.h * left.Tinf *dx)/(k + left.h * dx);
            break;
        default : break;
        }

        switch (right.type) {
        case BC_DIRICHLET:
            T[IDX(m-1,j)] = right.Twall;
            break;
        case BC_NEWMANN:
            T[IDX(m-1,j)] = T[IDX(m-2,j)] + right.q * (dx/k);
            break;
        case BC_CONVECTION:
            T[IDX(m-1,j)] = (k * T[IDX(m-2,j)] + right.h * right.Tinf * dx)/(k + right.h * dx);
            break;
        default : break;
        }
    }
}

void print_mesh(float *T, int m, int n)
{
    printf("Temp:\n");
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {
            printf("%5.2f", T[IDX(i,j)]);
        }
        printf("\n");
    }
}

void render_mesh(SDL_Renderer *renderer, float *T, int m, int n)
{
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {
            float t = T[IDX(i,j)];
            int red = 255 * t;
            int blue =  255 * (1 - t);
            SDL_SetRenderDrawColor(renderer, red, 0, blue, SDL_ALPHA_OPAQUE);
            SDL_FRect rect = { i*cell, (n - j - 1)*cell, cell, cell };
            SDL_RenderFillRect(renderer, &rect);
        }
    }
    SDL_SetRenderDrawColor(renderer, 0, 0, 0, SDL_ALPHA_OPAQUE);
}

void inject_heat(float *T, int mx, int my)
{
    int cj = my / cell;
    int ci = mx / cell;

    int radius = 3;

    for (int di = -radius; di <= radius; di++) {
        for (int dj = -radius; dj <= radius; dj++) {
            int i = ci + di;
            int j = cj + dj;

            if (i>=0 && i<m && j>=0 && j<n)
                T[IDX(i,n-j-1)] = 1.0f;
        }
    }
}

SDL_AppResult SDL_AppInit(void **appstate, int argc, char *argv[])
{
    SDL_SetAppMetadata("Example Renderer Clear", "1.0", "com.example.renderer-clear");

    if (!SDL_Init(SDL_INIT_VIDEO)) {
        SDL_Log("Couldn't initialize SDL: %s", SDL_GetError());
        return SDL_APP_FAILURE;
    }

    if (!SDL_CreateWindowAndRenderer("examples/renderer/clear", cell * m, cell * n, SDL_WINDOW_RESIZABLE, &window, &renderer)) {
        SDL_Log("Couldn't create window/renderer: %s", SDL_GetError());
        return SDL_APP_FAILURE;
    }
    SDL_SetRenderLogicalPresentation(renderer, cell * m, cell * n, SDL_LOGICAL_PRESENTATION_LETTERBOX);

    T = malloc(m * n * sizeof(float));
    next = malloc(m * n * sizeof(float));
    init(T, m, n);
    init(next, m, n);
    apply_bc(T, m, n);

    return SDL_APP_CONTINUE;
}

SDL_AppResult SDL_AppEvent(void *appstate, SDL_Event *event)
{
    if (event->type == SDL_EVENT_QUIT) {
        return SDL_APP_SUCCESS;
    }
    if (event->type == SDL_EVENT_MOUSE_BUTTON_DOWN && paused) {
        SDL_ConvertEventToRenderCoordinates(renderer, event);
        inject_heat(T, event->button.x, event->button.y);
    }
    if (event->type == SDL_EVENT_MOUSE_MOTION && (event->motion.state & SDL_BUTTON_LMASK) && paused) {
        SDL_ConvertEventToRenderCoordinates(renderer, event);
        inject_heat(T, event->motion.x, event->motion.y);
    }
    if (event->type == SDL_EVENT_KEY_DOWN && (event->key.scancode == SDL_SCANCODE_SPACE)) {paused = !paused;}
    return SDL_APP_CONTINUE;
}

SDL_AppResult SDL_AppIterate(void *appstate)
{
    SDL_RenderClear(renderer);
    if (!paused) {
        step_solver(T, next, m, n);

        if (solver == SOLVER_JACOBI) {
            float *temp = T;
            T = next;
            next = temp;
        }

        apply_bc(T, m, n);
    }
    render_mesh(renderer, T, m, n);
    SDL_RenderPresent(renderer);
    return SDL_APP_CONTINUE;
}

void SDL_AppQuit(void *appstate, SDL_AppResult result)
{

}