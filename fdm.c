#include <stdio.h>
#include <stdlib.h>
#define SDL_MAIN_USE_CALLBACKS 1
#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <float.h>
#include <math.h>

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
    SOLVER_SOR,
    SOLVER_ANALYTICAL
} SolverType;

enum {
    MENU_SOLVER,
    SIMULATION
};

typedef struct {
    SDL_Window *window;
    SDL_Renderer *renderer;
    int state;

    int m, n;
    int cell;

    float dx;
    float k;

    float *T;
    float *next;
    float *T_exact;

    SolverType solver;
    float omega;

    Boundary top;
    Boundary bottom;
    Boundary left;
    Boundary right;

    bool paused;
    bool show_isotherms;
    bool show_flux;
} AppState;

void init(float *T, int m, int n)
{
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {T[IDX(i,j)] = 0;}
    }
}

void compute_analytical(float *T, int m, int n)
{
    int terms = 50;

    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {

            float x = (float)i / (m - 1);
            float y = (float)j / (n - 1);

            float sum = 0.0f;

        for (int k = 1; k <= terms; k += 2) {

            float npi = k * M_PI;

            float term =
                (4.0f / npi) *
                expf(npi * (y - 1.0f)) *
                sinf(npi * x);

            sum += term;
        }

            T[IDX(i,j)] = sum;
        }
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

void draw_button(SDL_Renderer *renderer,
                 int y_min, int y_max,
                 float mouse_y,
                 const char *text,
                 int x_text, int y_text)
{
    SDL_SetRenderScale(renderer, 3.0f, 3.0f);

    if (mouse_y > y_min && mouse_y < y_max) {
        SDL_SetRenderDrawColor(renderer, 255, 255, 0, SDL_ALPHA_OPAQUE);
    } else {
        SDL_SetRenderDrawColor(renderer, 255, 255, 255, SDL_ALPHA_OPAQUE);
    }

    SDL_RenderDebugText(renderer, x_text, y_text, text);
}

void render_solver_menu(SDL_Renderer *renderer)
{
    SDL_SetRenderDrawColor(renderer, 0, 0, 0, SDL_ALPHA_OPAQUE);
    SDL_RenderClear(renderer);

    SDL_SetRenderDrawColor(renderer, 255, 255, 255, SDL_ALPHA_OPAQUE);

    SDL_SetRenderScale(renderer, 7.0f, 7.0f);
    SDL_RenderDebugText(renderer, 20, 20, "STEADY SOLVER");

    float mx, my;
    SDL_GetMouseState(&mx, &my);

    draw_button(renderer, 250, 310, my, "Jacobi",        80, 90);
    draw_button(renderer, 310, 370, my, "Gauss-Seidel",  80, 110);
    draw_button(renderer, 370, 430, my, "SOR",           80, 130);
    draw_button(renderer, 430, 490, my, "Analytical", 80, 150);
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

void draw_isotherms(SDL_Renderer *r, float *T, int m, int n, int cell)
{
    SDL_SetRenderDrawColor(r, 0, 255, 0, SDL_ALPHA_OPAQUE);

    int levels = 10;

    for (int l = 1; l < levels; l++) {

        float iso = (float)l / levels;

        for (int i = 0; i < m - 1; i++) {
            for (int j = 0; j < n - 1; j++) {

                float t00 = T[IDX(i,j)];
                float t10 = T[IDX(i+1,j)];
                float t01 = T[IDX(i,j+1)];
                float t11 = T[IDX(i+1,j+1)];

                // simple marching squares (only basic cases)
                if ((t00 - iso) * (t10 - iso) < 0) {
                    int x1 = i * cell;
                    int y1 = (n - j - 1) * cell;
                    int x2 = (i+1) * cell;
                    int y2 = y1;
                    SDL_RenderLine(r, x1, y1, x2, y2);
                }

                if ((t00 - iso) * (t01 - iso) < 0) {
                    int x1 = i * cell;
                    int y1 = (n - j - 1) * cell;
                    int x2 = x1;
                    int y2 = (n - j - 2) * cell;
                    SDL_RenderLine(r, x1, y1, x2, y2);
                }
            }
        }
    }
}

void draw_flux(SDL_Renderer *r, float *T, int m, int n, int cell)
{
    SDL_SetRenderDrawColor(r, 255, 255, 255, SDL_ALPHA_OPAQUE);

    int seeds = 10;        // was 40 → less clutter
    int max_steps = 250;   // was 80 → longer lines
    float dt = 0.7f;       // was 0.4 → bigger steps

    // seed along TOP boundary (hot wall)
    for (int s = 1; s < seeds; s++) {

        float x = (float)s * (m - 1) / seeds;
        float y = n - 2; // just inside domain

        for (int k = 0; k < max_steps; k++) {

            int i = (int)x;
            int j = (int)y;

            if (i <= 0 || i >= m-1 || j <= 0 || j >= n-1)
                break;

            // ---- RK2 (midpoint integration) ----

            float dTx1 = (T[IDX(i+1,j)] - T[IDX(i-1,j)]) * 0.5f;
            float dTy1 = (T[IDX(i,j+1)] - T[IDX(i,j-1)]) * 0.5f;

            float vx1 = -dTx1;
            float vy1 = -dTy1;

            float len1 = sqrtf(vx1*vx1 + vy1*vy1);
            if (len1 < 1e-6f) break;

            vx1 /= len1;
            vy1 /= len1;

            float xm = x + vx1 * dt * 0.5f;
            float ym = y + vy1 * dt * 0.5f;

            int im = (int)xm;
            int jm = (int)ym;

            if (im <= 0 || im >= m-1 || jm <= 0 || jm >= n-1)
                break;

            float dTx2 = (T[IDX(im+1,jm)] - T[IDX(im-1,jm)]) * 0.5f;
            float dTy2 = (T[IDX(im,jm+1)] - T[IDX(im,jm-1)]) * 0.5f;

            float vx2 = -dTx2;
            float vy2 = -dTy2;

            float len2 = sqrtf(vx2*vx2 + vy2*vy2);
            if (len2 < 1e-6f) {
                // just continue straight a bit instead of dying
                vx2 = 0;
                vy2 = -1; // push downward
                len2 = 1;
            }

            vx2 /= len2;
            vy2 /= len2;

            float nx = x + vx2 * dt;
            float ny = y + vy2 * dt;

            // ---- draw segment ----

            int x1 = (int)(x * cell);
            int y1 = (int)((n - y - 1) * cell);

            int x2 = (int)(nx * cell);
            int y2 = (int)((n - ny - 1) * cell);

            SDL_RenderLine(r, x1, y1, x2, y2);

            x = nx;
            y = ny;
        }
    }
}

void handle_events_solver(SDL_Event *event, AppState *app)
{
    if (event->type == SDL_EVENT_MOUSE_BUTTON_DOWN) {
        int y = event->button.y;

        if (y > 250 && y < 310) {
            app->solver = SOLVER_JACOBI;
            app->state = SIMULATION;
        }

        if (y > 310 && y < 370) {
            app->solver = SOLVER_GAUSS_SEIDEL;
            app->state = SIMULATION;
        }

        if (y > 370 && y < 430) {
            app->solver = SOLVER_SOR;
            app->state = SIMULATION;
        }
        if (y > 430 && y < 490) {
            app->solver = SOLVER_ANALYTICAL;
            app->state = SIMULATION;
        }
    }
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

void handle_simulation_events(SDL_Event *event, AppState *app)
{
    if (event->type == SDL_EVENT_MOUSE_BUTTON_DOWN && app->paused) {
        SDL_ConvertEventToRenderCoordinates(app->renderer, event);
        inject_heat(app->T, event->button.x, event->button.y, app->m, app->n, app->cell);
    }
    if (event->type == SDL_EVENT_MOUSE_MOTION && (event->motion.state & SDL_BUTTON_LMASK) && app->paused) {
        SDL_ConvertEventToRenderCoordinates(app->renderer, event);
        inject_heat(app->T, event->motion.x, event->motion.y, app->m, app->n, app->cell);
    }
    if (event->type == SDL_EVENT_KEY_DOWN) {
        if (event->key.scancode == SDL_SCANCODE_SPACE) 
            app->paused = !app->paused;
        
        if (event->key.scancode == SDL_SCANCODE_T)
            app->show_isotherms = !app->show_isotherms;

        if (event->key.scancode == SDL_SCANCODE_Q)
            app->show_flux = !app->show_flux;
    }
}

SDL_AppResult SDL_AppInit(void **appstate, int argc, char *argv[])
{
    AppState *app = malloc(sizeof(AppState));
    *appstate = app;
    app->state = MENU_SOLVER;

    app->m = 200;
    app->n = 150;
    app->cell = 4;

    app->dx = 1.0f;
    app->k = 1.0f;

    app->solver = SOLVER_JACOBI;
    app->omega = 1.7f;

    app->paused = true;
    app->show_isotherms = false;
    app->show_flux = false;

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
    app->T_exact = malloc(app->m * app->n * sizeof(float));

    init(app->T, app->m, app->n);
    init(app->next, app->m, app->n);

    apply_bc(app->T, app->m, app->n,
             app->top, app->bottom,
             app->left, app->right,
             app->dx, app->k);
    compute_analytical(app->T_exact, app->m, app->n);
    return SDL_APP_CONTINUE;
}

SDL_AppResult SDL_AppEvent(void *appstate, SDL_Event *event)
{
    AppState *app = appstate;
    if (event->type == SDL_EVENT_QUIT) {
        return SDL_APP_SUCCESS;
    }
    switch (app->state)
    {
    case MENU_SOLVER:
        handle_events_solver(event, app);
        break;

    case SIMULATION:
        handle_simulation_events(event, app);
        break;
    }
    return SDL_APP_CONTINUE;
}

SDL_AppResult SDL_AppIterate(void *appstate)
{
    AppState *app = appstate;

    SDL_RenderClear(app->renderer);

    if (!app->paused && app->solver != SOLVER_ANALYTICAL) {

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

    switch (app->state)
    {
    case MENU_SOLVER:
        render_solver_menu(app->renderer);
        break;

    case SIMULATION:
        SDL_SetRenderScale(app->renderer, 1.0f, 1.0f);
        if (app->solver == SOLVER_ANALYTICAL) {
            render_mesh(app->renderer, app->T_exact,
                        app->m, app->n, app->cell);
        } else {
            render_mesh(app->renderer, app->T,
                        app->m, app->n, app->cell);
        }
        if (app->show_isotherms)
            draw_isotherms(app->renderer, app->T, app->m, app->n, app->cell);

        if (app->show_flux) 
            draw_flux(app->renderer, app->T, app->m, app->n, app->cell);
        break;
    }

    SDL_RenderPresent(app->renderer);
    return SDL_APP_CONTINUE;
}

void SDL_AppQuit(void *appstate, SDL_AppResult result)
{
    AppState *app = appstate;

    free(app->T);
    free(app->next);
    free(app->T_exact);
    free(app);
}