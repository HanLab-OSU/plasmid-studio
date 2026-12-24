//! Files opened from the Finder on macOS ("Open With", double-click, dropping a
//! file on the Dock icon).
//!
//! macOS does not put those files on the command line, as Linux and Windows
//! do: it sends the app an "open documents" Apple Event. The window library
//! (winit, through eframe) does not pass that event on, so without this module
//! macOS answers it itself with "the document could not be opened".
//!
//! `install` registers an observer before the event loop starts. When the app
//! is about to finish launching, the observer installs a handler for the event,
//! taking over from AppKit's own. The handler collects the files' paths, and
//! `App::update` opens them with the same loader the Open dialog uses. This
//! covers the file that launches the app and the files sent while it runs.

use std::ffi::{c_char, CStr};
use std::path::PathBuf;
use std::sync::{Mutex, OnceLock};

use eframe::egui;
use objc2::rc::Retained;
use objc2::runtime::{AnyObject, NSObject};
use objc2::{class, define_class, msg_send, sel, AllocAnyThread};
use objc2_foundation::NSString;

/// Apple Event codes: the 'aevt' class, the 'odoc' event and its '----' direct object.
const K_CORE_EVENT_CLASS: u32 = u32::from_be_bytes(*b"aevt");
const K_AE_OPEN_DOCUMENTS: u32 = u32::from_be_bytes(*b"odoc");
const KEY_DIRECT_OBJECT: u32 = u32::from_be_bytes(*b"----");

static PENDING: Mutex<Vec<PathBuf>> = Mutex::new(Vec::new());
static CTX: OnceLock<egui::Context> = OnceLock::new();

/// The files macOS asked the app to open since the last call.
pub fn take() -> Vec<PathBuf> {
    PENDING.lock().map(|mut v| std::mem::take(&mut *v)).unwrap_or_default()
}

/// Lets a file that arrives while the window is idle wake it up.
pub fn set_context(ctx: &egui::Context) {
    let _ = CTX.set(ctx.clone());
}

define_class!(
    #[unsafe(super(NSObject))]
    #[name = "PlasmidStudioOpenHandler"]
    struct OpenHandler;

    impl OpenHandler {
        /// NSApplicationWillFinishLaunchingNotification: AppKit has installed its
        /// own handlers by now, so this one replaces its "open documents" handler.
        #[unsafe(method(willFinishLaunching:))]
        fn will_finish_launching(&self, _note: *mut AnyObject) {
            unsafe {
                let manager: *mut AnyObject =
                    msg_send![class!(NSAppleEventManager), sharedAppleEventManager];
                if manager.is_null() {
                    return;
                }
                let _: () = msg_send![
                    manager,
                    setEventHandler: self,
                    andSelector: sel!(handleOpenDocuments:withReplyEvent:),
                    forEventClass: K_CORE_EVENT_CLASS,
                    andEventID: K_AE_OPEN_DOCUMENTS
                ];
            }
        }

        /// The "open documents" event: its direct object is a list of file URLs
        /// (or a single one).
        #[unsafe(method(handleOpenDocuments:withReplyEvent:))]
        fn handle_open_documents(&self, event: *mut AnyObject, _reply: *mut AnyObject) {
            let paths = unsafe { file_paths(event) };
            if paths.is_empty() {
                return;
            }
            if let Ok(mut pending) = PENDING.lock() {
                pending.extend(paths);
            }
            if let Some(ctx) = CTX.get() {
                ctx.request_repaint();
            }
        }
    }
);

unsafe fn file_paths(event: *mut AnyObject) -> Vec<PathBuf> {
    let mut out = Vec::new();
    if event.is_null() {
        return out;
    }
    let direct: *mut AnyObject = msg_send![event, paramDescriptorForKeyword: KEY_DIRECT_OBJECT];
    if direct.is_null() {
        return out;
    }
    let count: isize = msg_send![direct, numberOfItems];
    let mut items = Vec::new();
    if count > 0 {
        for i in 1..=count {
            // Apple Event lists count from 1
            let item: *mut AnyObject = msg_send![direct, descriptorAtIndex: i];
            items.push(item);
        }
    } else {
        items.push(direct);
    }
    for item in items {
        if item.is_null() {
            continue;
        }
        let url: *mut AnyObject = msg_send![item, fileURLValue];
        if url.is_null() {
            continue;
        }
        let path: *mut AnyObject = msg_send![url, path];
        if path.is_null() {
            continue;
        }
        let utf8: *const c_char = msg_send![path, UTF8String];
        if utf8.is_null() {
            continue;
        }
        out.push(PathBuf::from(CStr::from_ptr(utf8).to_string_lossy().into_owned()));
    }
    out
}

/// Call once, before `eframe::run_native`.
pub fn install() {
    unsafe {
        let handler: Retained<OpenHandler> = msg_send![OpenHandler::alloc(), init];
        let center: *mut AnyObject = msg_send![class!(NSNotificationCenter), defaultCenter];
        let name = NSString::from_str("NSApplicationWillFinishLaunchingNotification");
        let _: () = msg_send![
            center,
            addObserver: &*handler,
            selector: sel!(willFinishLaunching:),
            name: &*name,
            object: std::ptr::null_mut::<AnyObject>()
        ];
        // the notification centre does not keep its observers alive; this one
        // lives as long as the app
        std::mem::forget(handler);
    }
}
