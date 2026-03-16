#include <stdio.h>
#include <stdlib.h>
#define SDL_MAIN_USE_CALLBACKS 1
#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <float.h>

#define IDX(i,j) ((i)*n + (j))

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

typedef struct {

    SDL_Window *window;
    SDL_Renderer *renderer;

    int m, n;
    int cell;

    float dx;
    float k;

    float *T;
    float *next;

    SolverType solver;
    float omega;

    Boundary top;
    Boundary bottom;
    Boundary left;
    Boundary right;

    bool paused;

} AppState;

void init(float *T, int m, int n)
{
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {T[IDX(i,j)] = 0;}
    }
}

void step_solver(float *T, float *next, int m, int n,
                 SolverType solver, float omega)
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

void apply_bc(float *T, int m, int n,
              Boundary top, Boundary bottom,
              Boundary left, Boundary right,
              float dx, float k)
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

void render_mesh(SDL_Renderer *renderer, float *T, int m, int n, int cell)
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

void inject_heat(float *T, int mx, int my, int m, int n, int cell)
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
    AppState *app = malloc(sizeof(AppState));
    *appstate = app;

    app->m = 150;
    app->n = 150;
    app->cell = 4;

    app->dx = 1.0f;
    app->k = 1.0f;

    app->solver = SOLVER_JACOBI;
    app->omega = 1.7f;

    app->paused = true;

    app->top = (Boundary){BC_DIRICHLET,1,0,0,0};
    app->bottom = (Boundary){BC_DIRICHLET,0,0,0,0};
    app->left = (Boundary){BC_DIRICHLET,0,0,0,0};
    app->right = (Boundary){BC_DIRICHLET,0,0,0,0};

    if (!SDL_Init(SDL_INIT_VIDEO))
        return SDL_APP_FAILURE;

    if (!SDL_CreateWindowAndRenderer(
        "Heat Solver",
        app->cell * app->m,
        app->cell * app->n,
        SDL_WINDOW_RESIZABLE,
        &app->window,
        &app->renderer))
        return SDL_APP_FAILURE;

    SDL_SetRenderLogicalPresentation(
        app->renderer,
        app->cell * app->m,
        app->cell * app->n,
        SDL_LOGICAL_PRESENTATION_LETTERBOX);

    app->T = malloc(app->m * app->n * sizeof(float));
    app->next = malloc(app->m * app->n * sizeof(float));

    init(app->T, app->m, app->n);
    init(app->next, app->m, app->n);

    apply_bc(app->T, app->m, app->n,
             app->top, app->bottom,
             app->left, app->right,
             app->dx, app->k);
    return SDL_APP_CONTINUE;
}

SDL_AppResult SDL_AppEvent(void *appstate, SDL_Event *event)
{
    AppState *app = appstate;
    if (event->type == SDL_EVENT_QUIT) {
        return SDL_APP_SUCCESS;
    }
    if (event->type == SDL_EVENT_MOUSE_BUTTON_DOWN && app->paused) {
        SDL_ConvertEventToRenderCoordinates(app->renderer, event);
        inject_heat(app->T, event->button.x, event->button.y, app->m, app->n, app->cell);
    }
    if (event->type == SDL_EVENT_MOUSE_MOTION && (event->motion.state & SDL_BUTTON_LMASK) && app->paused) {
        SDL_ConvertEventToRenderCoordinates(app->renderer, event);
        inject_heat(app->T, event->motion.x, event->motion.y, app->m, app->n, app->cell);
    }
    if (event->type == SDL_EVENT_KEY_DOWN && (event->key.scancode == SDL_SCANCODE_SPACE)) {app->paused = !app->paused;}
    return SDL_APP_CONTINUE;
}

SDL_AppResult SDL_AppIterate(void *appstate)
{
    AppState *app = appstate;

    SDL_RenderClear(app->renderer);

    if (!app->paused) {

        step_solver(app->T, app->next,
                    app->m, app->n,
                    app->solver, app->omega);

        if (app->solver == SOLVER_JACOBI) {
            float *tmp = app->T;
            app->T = app->next;
            app->next = tmp;
        }

        apply_bc(app->T,
                 app->m, app->n,
                 app->top, app->bottom,
                 app->left, app->right,
                 app->dx, app->k);
    }

    render_mesh(app->renderer,
                app->T,
                app->m,
                app->n,
                app->cell);

    SDL_RenderPresent(app->renderer);
    return SDL_APP_CONTINUE;
}

void SDL_AppQuit(void *appstate, SDL_AppResult result)
{
    AppState *app = appstate;

    free(app->T);
    free(app->next);
    free(app);
}