#import <AppKit/AppKit.h>
#import <objc/runtime.h>
#include <node_api.h>

// Owned by the toolbar, never by the renderer. Keep AppKit targets on the main thread.
@interface ATOPToolbarDelegate : NSObject <NSToolbarDelegate>
@property(nonatomic) napi_threadsafe_function send;
@property(nonatomic, copy) NSArray<NSString *> *order;
@property(nonatomic, copy) NSDictionary *commands;
@end

@implementation ATOPToolbarDelegate
- (NSArray *)toolbarDefaultItemIdentifiers:(NSToolbar *)toolbar { return self.order; }
- (NSArray *)toolbarAllowedItemIdentifiers:(NSToolbar *)toolbar { return self.order; }

- (void)configure:(NSToolbarItem *)item {
    NSDictionary *command = self.commands[item.itemIdentifier];
    if (!command) return;
    item.label = command[@"label"];
    item.toolTip = item.label;
    item.paletteLabel = item.label;
    item.image = [NSImage imageWithSystemSymbolName:command[@"symbol"] accessibilityDescription:item.label];
    item.enabled = [command[@"enabled"] boolValue];
}

- (NSToolbarItem *)toolbar:(NSToolbar *)toolbar itemForItemIdentifier:(NSString *)identifier
 willBeInsertedIntoToolbar:(BOOL)insert {
    if (!self.commands[identifier]) return nil;
    NSToolbarItem *item = [[NSToolbarItem alloc] initWithItemIdentifier:identifier];
    item.autovalidates = NO;
    item.bordered = YES;
    item.target = self;
    item.action = @selector(invoke:);
    [self configure:item];
    return item;
}

- (void)invoke:(NSToolbarItem *)item {
    if (!item.enabled || !self.send) return;
    char *command = strdup(item.itemIdentifier.UTF8String);
    if (napi_call_threadsafe_function(self.send, command, napi_tsfn_nonblocking) != napi_ok) free(command);
}
- (void)dealloc {
    if (_send) napi_release_threadsafe_function(_send, napi_tsfn_release);
}
@end

static void dispatchCommand(napi_env env, napi_value callback, void *context, void *data) {
    if (env && callback) {
        napi_value idValue, receiver;
        napi_get_undefined(env, &receiver);
        napi_create_string_utf8(env, data, NAPI_AUTO_LENGTH, &idValue);
        napi_call_function(env, receiver, callback, 1, &idValue, NULL);
    }
    free(data);
}

static char ownerKey;

// The handle comes directly from BrowserWindow.getNativeWindowHandle() in the main process.
static napi_value syncToolbar(napi_env env, napi_callback_info info) {
    size_t argc = 3, length = 0;
    napi_value args[3], result;
    void *handle = NULL;
    napi_get_cb_info(env, info, &argc, args, NULL, NULL);
    if (argc != 3 || !NSThread.isMainThread ||
        napi_get_buffer_info(env, args[0], &handle, &length) != napi_ok || length != sizeof(void *)) {
        napi_throw_type_error(env, NULL, "Invalid native window");
        return NULL;
    }
    NSView *view = (__bridge NSView *)*(void **)handle;
    NSWindow *window = view.window;
    if (!window || napi_get_buffer_info(env, args[1], &handle, &length) != napi_ok) {
        napi_throw_error(env, NULL, "Missing window or toolbar state");
        return NULL;
    }
    NSDictionary *state = [NSJSONSerialization JSONObjectWithData:[NSData dataWithBytes:handle length:length]
                                                            options:0 error:nil];
    NSToolbar *bar = window.toolbar;
    ATOPToolbarDelegate *delegate = objc_getAssociatedObject(bar, &ownerKey);
    BOOL install = !delegate;
    if (install) {
        delegate = [ATOPToolbarDelegate new];
        napi_threadsafe_function send;
        napi_value name;
        napi_create_string_utf8(env, "ATOP toolbar", NAPI_AUTO_LENGTH, &name);
        if (napi_create_threadsafe_function(env, args[2], NULL, name, 16, 1, NULL, NULL, NULL,
                                             dispatchCommand, &send) != napi_ok) {
            napi_throw_error(env, NULL, "Could not bind toolbar");
            return NULL;
        }
        napi_unref_threadsafe_function(env, send);
        delegate.send = send;
        bar = [[NSToolbar alloc] initWithIdentifier:@"org.atopscreen.workspace"];
        objc_setAssociatedObject(bar, &ownerKey, delegate, OBJC_ASSOCIATION_RETAIN_NONATOMIC);
        bar.delegate = delegate;
        bar.displayMode = NSToolbarDisplayModeIconOnly;
        window.toolbarStyle = NSWindowToolbarStyleUnified;
    }
    delegate.commands = state[@"commands"];
    NSMutableArray *order = [state[@"order"] mutableCopy];
    [order replaceObjectAtIndex:[order indexOfObject:@"space"] withObject:NSToolbarFlexibleSpaceItemIdentifier];
    BOOL changed = ![order isEqualToArray:delegate.order];
    delegate.order = order;
    if (install) {
        window.toolbar = bar;
        bar.visible = YES;
    } else if (changed) {
        while (bar.items.count) [bar removeItemAtIndex:bar.items.count - 1];
        for (NSString *identifier in order) [bar insertItemWithItemIdentifier:identifier atIndex:bar.items.count];
    }
    for (NSToolbarItem *item in bar.items) [delegate configure:item];
    window.subtitle = state[@"subtitle"];
    NSString *appearance = state[@"appearance"];
    window.appearance = [appearance isEqual:@"dark"] ? [NSAppearance appearanceNamed:NSAppearanceNameDarkAqua] :
        [appearance isEqual:@"light"] ? [NSAppearance appearanceNamed:NSAppearanceNameAqua] : nil;
    napi_create_uint32(env, (uint32_t)bar.items.count, &result);
    return result;
}

NAPI_MODULE_INIT() {
    napi_value sync;
    napi_create_function(env, "sync", NAPI_AUTO_LENGTH, syncToolbar, NULL, &sync);
    napi_set_named_property(env, exports, "sync", sync);
    return exports;
}
